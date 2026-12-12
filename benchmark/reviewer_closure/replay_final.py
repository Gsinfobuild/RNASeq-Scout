"""Replay Scout with archived exact SRA methods and the existing GEO snapshot."""

import argparse
import gzip
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

from source_panel import read_tsv


def replay(prior, archive, engine, scout):
    sys.path[:0] = [str(scout.resolve()), str(prior.resolve()), str(engine.resolve())]
    from replay import run
    from rnaseq_nav.navigator import RNASeqNavigator

    navigator = RNASeqNavigator(email=os.environ.get("NCBI_EMAIL"))
    methods = {}
    with gzip.open(archive / "sources/review_evidence.jsonl.gz", "rt", encoding="utf-8") as handle:
        for item in map(json.loads, handle):
            texts = [item[key] for key in ("design_description", "construction_protocol") if item.get(key)]
            methods[item["accession"]] = "\n".join(dict.fromkeys(texts))
    manifest = read_tsv(archive / "manifest.tsv")
    if methods.keys() != {item["accession"] for item in manifest}:
        raise ValueError("Archived experiment methods do not cover the frozen manifest")
    requests = {}

    def frozen_methods(accession):
        result = methods[accession]
        requests[accession] = bool(result)
        return result

    args = argparse.Namespace(prior=prior, output=archive, scout=scout, run="closure_final")
    with patch.object(navigator.discovery.client, "fetch_experiment_methods", side_effect=frozen_methods):
        run(args, navigator, manifest)
    path = archive / "predictions/closure_final_run.json"
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload["exact_sra_methods_requested"] = requests
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prior", "archive", "engine", "scout"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    replay(args.prior, args.archive, args.engine, args.scout)
