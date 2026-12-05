"""Exercise the UI export function without starting the Streamlit application."""
import ast
from dataclasses import asdict, is_dataclass
from html import escape, unescape
from io import BytesIO
import json
from pathlib import Path
import re
from types import SimpleNamespace

import pytest


def test_pdf_exports_compatibility_and_publication_evidence_without_ui_calls():
    pytest.importorskip("reportlab")
    pypdf = pytest.importorskip("pypdf")
    path = Path(__file__).resolve().parents[1]/"rnaseq_nav/ui/app.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = {"get_value", "format_number", "clean_ui_value", "object_to_dict", "build_pdf"}
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    scope = dict(BytesIO=BytesIO, escape=escape, unescape=unescape, re=re, json=json,
                 asdict=asdict, is_dataclass=is_dataclass)
    # No Streamlit binding: the export must not create widgets or duplicate UI.
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), scope)
    result = SimpleNamespace(
        report=SimpleNamespace(title="Sample B7", summary="Metagenomic amplicon data"),
        modality_insight=SimpleNamespace(rna_seq_compatible=False, modality="Amplicon sequencing"),
        source_aware_evidence=SimpleNamespace(
            retrieval_status="Completed", searched_accessions=["PRJNA123456"],
            source_conflicts=["Repository MiniSeq; study MiSeq. Possible discrepancy."], warnings=[],
            items=[SimpleNamespace(identifier="PMC12345", title="Microbial study", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC12345/",
                                   details={"scope": "Study-level; sample mapping not established.",
                                            "methods_evidence": [{"observations": ["16S marker sequencing"]}]})],
        ),
    )
    pdf = scope["build_pdf"](result, "SRR123456")
    assert pdf.startswith(b"%PDF")
    text = " ".join(page.extract_text() for page in pypdf.PdfReader(BytesIO(pdf)).pages)
    for value in ["Conventional bulk RNA-seq compatible", "No", "MiniSeq", "MiSeq", "16S marker sequencing", "sample mapping not established", "PMC12345"]:
        assert value in text
