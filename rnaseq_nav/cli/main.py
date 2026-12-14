"""Command-line access to the same inspection, file check and PDF as the UI."""
import os
from pathlib import Path

from rnaseq_nav.accession import collection_field
from rnaseq_nav.cli.parser import create_parser
from rnaseq_nav.clients.ena import ENAClient
from rnaseq_nav.exporters.inspection import collect_files, json_bytes, snapshot
from rnaseq_nav.navigator import RNASeqNavigator


def main(argv=None):
    parser = create_parser()
    args = parser.parse_args(argv)
    if args.command != "inspect":
        parser.print_help()
        return
    email = args.email or os.environ.get("NCBI_EMAIL")
    if not email:
        parser.error("Set NCBI_EMAIL or pass --email to contact NCBI.")
    if args.pdf and args.save_json and Path(args.pdf).resolve() == Path(args.save_json).resolve():
        parser.error("Choose separate PDF and JSON paths.")
    navigator = RNASeqNavigator(email=email)
    study_samples = args.study_biosamples
    if study_samples is None:
        study_samples = bool(collection_field(args.accession)) or args.accession.strip().upper().startswith("GSE")
    result = navigator.inspect(
        args.accession, detailed=True, publications=not args.no_publications,
        enrich_study_biosamples=study_samples, study_biosample_limit=args.limit,
        geo_sample_limit=args.limit)
    if not result.success:
        parser.error(result.error or "Inspection failed.")
    collect_files(result, ENAClient().fetch_run_files, enabled=not args.no_files,
                  fallback=navigator.discovery.client.fetch_run_locations)
    data = snapshot(result)
    raw = json_bytes(data)
    if args.pdf:
        from rnaseq_nav.exporters.inspection_pdf import render_pdf
        path = Path(args.pdf)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(render_pdf(data, raw))
    if args.save_json:
        path = Path(args.save_json)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    if args.json:
        print(raw.decode("utf-8"))
    else:
        s = data["decision_summary"]
        print(s["accession"], s["title"], sep="  ")
        print(s["assay"], s["verdict"], sep=" | ")
        print(s["scope"], s["files"])
        for i, step in enumerate(s["actions"], 1):
            print(f"{i}. {step}")
        if args.raw:
            sources = {"accession": data["metadata"]["source_records"],
                       "libraries": [r["source_records"] for r in data["metadata"]["study_experiments"]]}
            print(json_bytes(sources).decode("utf-8"))
        if args.validation:
            print(json_bytes(data["validation"]).decode("utf-8"))


if __name__ == "__main__":
    main()
