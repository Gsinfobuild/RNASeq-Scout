"""Draft nf-core/rnaseq sample sheet and repository file preflight rows."""
from __future__ import annotations


def build_sample_sheet(result, file_report: dict, linked_records=None) -> tuple[list[dict], list[dict]]:
    """Build draft rows from retrieved run/sample links and ENA file metadata.

    The returned sample sheet is a starting point only. It cannot establish
    strandedness, biological replication, or whether a remote file can be
    downloaded in the user's execution environment.
    """
    glance = getattr(result, "experiment_at_glance", None)
    if isinstance(linked_records, dict):
        records = list(linked_records.get("experiments", []) or [])
    else:
        records = list(getattr(linked_records, "experiments", []) or [])
    if not records:
        records = list(getattr(glance, "study_experiments", []) or [])
    if not records:
        records = list(getattr(getattr(result, "metadata", None), "study_experiments", []) or [])

    if not records:
        metadata = getattr(result, "metadata", None)
        run = getattr(getattr(metadata, "run", None), "accession", "")
        sample = getattr(getattr(metadata, "sample", None), "biosample", "") or getattr(getattr(metadata, "sample", None), "accession", "")
        experiment = getattr(getattr(metadata, "experiment", None), "accession", "")
        run_ids = [item.get("accession") for item in getattr(metadata, "run_details", []) if item.get("accession")]
        records = [{
            "run_accessions": list(dict.fromkeys(run_ids)) or ([run] if run else []),
            "layout": getattr(getattr(metadata, "experiment", None), "layout", ""),
            "biosample_accession": sample,
            "sample_accession": sample,
            "experiment_accession": experiment,
        }]

    sheet_rows: list[dict] = []
    preflight_rows: list[dict] = []
    seen_runs = set()
    for record in records:
        get = record.get if isinstance(record, dict) else lambda key, default="": getattr(record, key, default)
        sample_id = (
            get("biosample_accession", "")
            or get("sample_accession", "")
            or get("experiment_accession", "")
        )
        for run in get("run_accessions", []) or []:
            run = str(run).strip().upper()
            if not run or run in seen_runs:
                continue
            seen_runs.add(run)
            report = file_report.get(run, {}) or {}
            files = list(report.get("fastq_files", []) or [])
            layout = str(report.get("library_layout", "") or get("layout", "")).upper()
            if len(files) > 2:
                read1 = ""
                read2 = ""
                recommendation = "More than two files listed; inspect the run and assign reads manually."
            elif len(files) == 2 and layout != "PAIRED":
                read1 = ""
                read2 = ""
                recommendation = "Two files are listed but the layout is not reported as paired; assign reads manually."
            elif len(files) == 2:
                read1 = files[0].get("url", "")
                read2 = files[1].get("url", "")
                recommendation = "File URLs listed; verify access, checksums, pairing, and strandedness before running a workflow."
            elif files:
                read1 = files[0].get("url", "")
                read2 = ""
                recommendation = "File URL listed; verify access, checksum, and strandedness before running a workflow."
            elif not files:
                read1 = ""
                read2 = ""
                recommendation = report.get("availability", "No ENA FASTQ file record found")
            if len(files) == 1 and layout == "PAIRED":
                recommendation = "Paired layout reported but only one file URL listed; review before analysis."

            sheet_rows.append({
                "sample": str(sample_id or run),
                "fastq_1": read1,
                "fastq_2": read2,
                "strandedness": "auto",
            })
            sizes = [item.get("bytes") for item in files if item.get("bytes") is not None]
            preflight_rows.append({
                "run_accession": run,
                "sample": str(sample_id or run),
                "availability": report.get("availability", "No ENA FASTQ file record found"),
                "library_layout": layout,
                "fastq_file_count": len(files),
                "fastq_urls": "; ".join(str(item.get("url", "")) for item in files if item.get("url")),
                "md5_checksums": "; ".join(str(item.get("md5", "")) for item in files if item.get("md5")),
                "reported_total_bytes": sum(sizes) if sizes else "",
                "reported_read_count": report.get("read_count", ""),
                "reported_base_count": report.get("base_count", ""),
                "preflight_note": recommendation,
            })
    return sheet_rows, preflight_rows
