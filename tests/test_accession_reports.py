"""End-to-end inspection invariants. All repository traffic is replaced with fixtures."""
import io
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, call, patch
import xml.etree.ElementTree as ET

import pytest

from rnaseq_nav import RNASeqNavigator
from rnaseq_nav.clients.ncbi import NCBIClient
from rnaseq_nav.exporters.inspection import brief, collect_files, inventory, json_bytes, snapshot, study_links
from rnaseq_nav.intelligence.workflow_steps import next_steps
from rnaseq_nav.parsers.sra_parser import SRAParser


def summary(n=1, strategy="RNA-Seq"):
    return dict(ExpXml=f"""<Summary><Title>Library {n}</Title>
        <Platform instrument_model="Test platform">ILLUMINA</Platform></Summary>
        <Experiment acc="SRX{n}" name="test"/><Study acc="SRP1" name="Study title"/>
        <Sample acc="SRS{n}"/><Organism ScientificName="Mus musculus"/>
        <Library_descriptor><LIBRARY_NAME>library-{n}</LIBRARY_NAME>
        <LIBRARY_STRATEGY>{strategy}</LIBRARY_STRATEGY><LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
        <LIBRARY_SOURCE>TRANSCRIPTOMIC</LIBRARY_SOURCE><LIBRARY_SELECTION>cDNA</LIBRARY_SELECTION>
        <LIBRARY_CONSTRUCTION_PROTOCOL>Example procedure.</LIBRARY_CONSTRUCTION_PROTOCOL>
        </Library_descriptor>""",
        Runs=f'<Run acc="SRR{n}1" total_bases="300" total_spots="0" is_public="false"/>'
             f'<Run acc="SRR{n}2" total_bases="500" is_public="true"/>')


def navigator():
    nav = RNASeqNavigator(email="test@example.com")
    nav.discovery.client = Mock(spec=NCBIClient)
    nav.discovery.client.fetch.return_value = [summary()]
    nav.discovery.client.fetch_many.return_value = {"SRX1": [summary()], "SRX2": [summary(2)]}
    nav.discovery.client.fetch_experiment_methods.return_value = ""
    nav.discovery.geo_client.fetch = Mock(side_effect={
        "GSE1": "!Series_geo_accession = GSE1\n!Series_title = Series one\n"
                "!Series_sample_id = GSM1\n!Series_sample_id = GSM2\n"
                "!Series_supplementary_file = https://example.org/counts.tsv",
        "GSM1": "!Sample_geo_accession = GSM1\n!Sample_series_id = GSE1\n"
                "!Sample_title = Sample one\n!Sample_relation = SRA: SRX1\n"
                "!Sample_data_processing = one\n!Sample_data_processing = two",
        "GSM2": "!Sample_geo_accession = GSM2\n!Sample_title = Second\n!Sample_relation = SRA: SRX2",
    }.__getitem__)
    return nav


def inspect(nav, accession="SRX1", **options):
    result = nav.inspect(accession, publications=False, **options)
    assert result.success, result.error
    return result


def test_run_scope_and_unreported_values():
    nav = navigator()
    result = inspect(nav)
    assert brief(result)["counts"] == {"Samples": 1, "Experiments": 1, "Runs": 2, "Bases": 800, "Spots": None}
    only = inspect(nav, "SRR11")
    assert list(inventory(only)[2]) == ["SRR11"]
    assert brief(only)["counts"]["Spots"] == 0
    assert inventory(only)[2]["SRR11"]["public"] is False
    assert not nav.inspect("SRR999", publications=False).success
    assert not nav.inspect("SRX2", publications=False).success
    row, = SRAParser().parse_study_experiments([[summary()]])
    assert (row.instrument, row.library_name, row.layout) == ("Test platform", "library-1", "PAIRED")
    assert row.run_accessions == ["SRR11", "SRR12"]


def test_study_does_not_inherit_first_run():
    nav = navigator()
    nav.discovery.client.fetch_study.return_value = ([summary(), summary(2, "ATAC-seq")], 2)
    result = inspect(nav, "SRP1")
    nav.discovery.client.fetch.assert_not_called()
    assert result.metadata.study.title == "Study title"
    assert not result.metadata.run.accession and not result.metadata.experiment.accession
    assert not result.metadata.sample.accession
    assert all(issue.section not in ("Run", "Experiment") for issue in result.validation.issues)
    assert brief(result)["counts"]["Runs"] == 4
    assert brief(result)["compatible"] != "Yes"
    assert study_links(result, 1)["truncated"]


@pytest.mark.parametrize("code, level", [("PRJNA9", "BioProject"), ("SAMN7", "BioSample"), ("SRS1", "SRA sample")])
def test_collection_entry_points_exclude_nonmatching_records(code, level):
    nav = navigator()
    rows = [summary(), summary(2), summary(3)]
    for row in rows[:2]:
        row["ExpXml"] = row["ExpXml"].replace("SRS2", "SRS1")
        row["ExpXml"] += "<Bioproject>PRJNA9</Bioproject><Biosample>SAMN7</Biosample>"
    nav.discovery.client.fetch_study.return_value = (rows, 3)
    nav.discovery.client.fetch_bioproject.return_value = b"<Project/>"
    result = inspect(nav, code)
    s = brief(result)
    assert s["level"] == level and s["partial"]
    assert inventory(result)[1] == ["SRX1", "SRX2"]
    assert s["counts"]["Samples"] == 1
    assert not nav.inspect("SRP999", publications=False).success


def test_no_geo_sample_records_is_not_a_complete_study():
    nav = navigator()
    nav.discovery.geo_client.fetch.side_effect = None
    nav.discovery.geo_client.fetch.return_value = "!Series_geo_accession = GSE5\n!Series_title = No samples"
    assert brief(inspect(nav, "GSE5"))["partial"]
    assert not nav.inspect("GPL5", publications=False).success
    nav.discovery.client.fetch.assert_not_called()


def test_series_reuses_source_and_batches_unique_experiments():
    nav = navigator()
    result = inspect(nav, "GSE1")
    assert nav.discovery.geo_client.fetch.call_args_list == [call("GSE1"), call("GSM1"), call("GSM2")]
    nav.discovery.client.fetch_many.assert_called_once_with(["SRX1", "SRX2"])
    nav.discovery.client.fetch.assert_not_called()
    assert brief(result)["supplementary_files"] == ["https://example.org/counts.tsv"]
    assert brief(result)["counts"]["Runs"] == 4
    assert not brief(result)["partial"]
    limited = inspect(nav, "GSE1", geo_sample_limit=1)
    assert brief(limited)["partial"]
    assert brief(limited)["compatible"] == "Uncertain"
    assert "1 of 2 GEO samples" in brief(limited)["scope"]


def test_gsm_keeps_parent_and_repeated_fields_but_rejects_unrelated_runs():
    nav = navigator()
    result = inspect(nav, "GSM1")
    assert result.metadata.study.title == "Series one"
    assert inventory(result)[1] == ["SRX1"]
    assert brief(result)["counts"]["Runs"] == 2
    assert result.metadata.source_records["GSM1"]["Sample_data_processing"] == ["one", "two"]
    nav.discovery.client.fetch.return_value = [summary(9)]
    failed = inspect(nav, "GSM1")
    assert not inventory(failed)[2]
    assert any("did not match" in v for v in brief(failed)["warnings"])


def exposure_series(labels):
    nav = navigator()
    fields = {"GSE1": "!Series_geo_accession = GSE1\n!Series_title = Example series\n"
                      "!Series_supplementary_file = https://example.org/supplement.txt.gz"}
    responses = {}
    for n, label in enumerate(labels, start=1):
        fields["GSE1"] += f"\n!Series_sample_id = GSM{n}"
        title = "Control" if label == "Control" else "Sample"
        record = (f"!Sample_geo_accession = GSM{n}\n!Sample_title = {title}_{n}\n"
                  f"!Sample_relation = SRA: SRX{n}\n!Sample_organism_ch1 = Danio rerio\n"
                  "!Sample_treatment_protocol_ch1 = Both groups were sampled.")
        if label:
            record += f"\n!Sample_characteristics_ch1 = exposure: {label}"
        fields[f"GSM{n}"] = record
        responses[f"SRX{n}"] = [summary(n)]
    nav.discovery.geo_client.fetch.side_effect = fields.__getitem__
    nav.discovery.client.fetch_many.return_value = responses
    return nav


def test_design_uses_complete_sample_exposures_without_claiming_replicates():
    result = inspect(exposure_series(["100 nM BPA", "100 nM BPA", "Control", "Control"]), "GSE1")
    design = result.design_insight
    assert design.reported_groups["counts"] == {"100 nM BPA": 2, "Control": 2}
    assert (design.condition, design.control, design.treatment) == ("exposure", "Control", "100 nM BPA")
    assert design.design_confidence == "Partially characterized"
    assert result.reanalysis_readiness.verdict == "Exploratory use only"
    assert not result.analysis_plan.design_formula.startswith("~")
    assert "biological replication by group" in " ".join(result.suitability_insight.missing_information)
    assert "100 nM BPA" in brief(result)["actions"][-1]
    warnings = " ".join(brief(result)["warnings"] + result.reanalysis_readiness.not_established)
    assert "No explicit control" not in warnings
    assert "control group could not" not in warnings
    assert "run availability could not" not in warnings
    assert "Treatment information could not" not in warnings
    checks = {c["requirement"]: c for c in result.metadata_completeness["checks"]}
    assert checks["Experimental factors"]["evidence"] == "exposure"
    assert "supplementary" in checks["Processed data files"]["evidence"]


@pytest.mark.parametrize("labels,limit", [
    (["100 nM BPA", "Control", "Control"], 2),
    (["100 nM BPA", "Control", ""], 3),
    (["100 nM BPA", "Control", "50 nM BPA"], 3),
    (["100 nM BPA", "Control", "Control\n!Sample_characteristics_ch1 = exposure: 100 nM BPA"], 3),
    (["100 nM BPA", "Control", "unknown"], 3),
])
def test_partial_or_ambiguous_series_cannot_assert_a_two_group_design(labels, limit):
    result = inspect(exposure_series(labels), "GSE1", geo_sample_limit=limit)
    assert not result.design_insight.reported_groups
    assert result.reanalysis_readiness.verdict != "Ready for reanalysis"


def test_multiple_libraries_for_a_sample_are_not_additional_replicates():
    from rnaseq_nav.intelligence.sample_evidence import reported_study_groups

    result = inspect(exposure_series(["100 nM BPA", "Control"]), "GSE1")
    rows = result.sample_design_evidence
    second_library = dict(rows[0], experiment_accession="SRX5")
    grouped = reported_study_groups(rows + [second_library], result.experiment_at_glance, "GSE1")
    assert grouped["counts"] == {"100 nM BPA": 1, "Control": 1}
    different = dict(rows[1], sample_accession=rows[0]["sample_accession"])
    assert not reported_study_groups(rows + [different], result.experiment_at_glance, "GSE1")


def test_gsm_multiple_links_keep_library_evidence_separate():
    nav = navigator()
    nav.discovery.geo_client.fetch.side_effect = None
    nav.discovery.geo_client.fetch.return_value = (
        "!Sample_geo_accession = GSM3\n!Sample_relation = SRA: SRX1\n"
        "!Sample_relation = SRA: SRX2\n!Sample_relation = SRA: SRX2")
    result = inspect(nav, "GSM3")
    first, second = result.metadata.study_experiments
    assert "SRX2" not in first.source_records and "SRX1" not in second.source_records
    assert inventory(result)[1] == ["SRX1", "SRX2"]
    assert len(inventory(result)[2]) == 4


def test_files_are_unique_and_archive_metadata_is_not_a_fastq_listing():
    result = inspect(navigator())
    result.linked_records = {"experiments": [{"run_accessions": ["SRR11", "SRR12"]}]}
    fetch = Mock(return_value={"SRR11": {"fastq_files": [{"url": "https://example.org/read.gz"}]}})
    fallback = Mock(return_value={"SRR12": [{"filename": "data.sra"}], "SRR9": [{"filename": "wrong.sra"}]})
    files = collect_files(result, fetch, fallback=fallback)
    fetch.assert_called_once_with(("SRR11", "SRR12"))
    fallback.assert_called_once_with(["SRR12"])
    assert len(files["draft"]) == 2 and not files["draft"][1]["fastq_1"]
    assert set(files["archive_files"]) == {"SRR12"}
    assert "1 of 2" in files["status"]
    offline = collect_files(result, Mock(side_effect=TimeoutError), fallback=fallback)
    assert "TimeoutError" in offline["error"]
    assert "SRR12" in offline["archive_files"]
    assert not collect_files(result, fetch, enabled=False)["requested"]
    assert fetch.call_count == 1


def test_exact_sra_package_excludes_sibling_run_files():
    nav = navigator()
    nav.discovery.client.fetch_experiment_package.return_value = dict(
        accession="SRX1", methods="Example", run_files={"SRR11": [{"size": "5"}], "SRR12": [{"size": "9"}]})
    result = inspect(nav, "SRR11", detailed=True)
    assert list(result.metadata.source_records["SRA_package"]["run_files"]) == ["SRR11"]
    xml = ET.fromstring('<ROOT><RUN accession="SRR11"><SRAFiles><SRAFile filename="a">'
                        '<Alternatives url="s3://bucket/a"/></SRAFile></SRAFiles></RUN>'
                        '<RUN accession="SRR12"/></ROOT>')
    assert NCBIClient._package_files(xml, {"SRR11"}) == {
        "SRR11": [{"filename": "a", "alternatives": [{"url": "s3://bucket/a"}]}]}


@pytest.mark.parametrize("label, expected", [("Single-cell RNA-seq", "barcodes"), ("Ribosome profiling", "footprint"),
                                              ("Mixed assays", "separate"), ("Long-read RNA-seq", "isoforms")])
def test_assay_specific_next_steps(label, expected):
    m = SimpleNamespace(modality=label, rna_seq_compatible=False)
    assert expected in " ".join(next_steps(m))
    assert "missing sample" in next_steps(m, partial=True)[0]


def test_pdf_attachment_and_long_source_text_round_trip():
    reader = pytest.importorskip("pypdf").PdfReader
    from rnaseq_nav.exporters.inspection_pdf import render_pdf
    result = inspect(navigator())
    result.metadata.study.description = "α & β <replicate> " + "Z"*8000 + " ENDOFTEXT"
    data = snapshot(result)
    raw = json_bytes(data)
    doc = reader(io.BytesIO(render_pdf(data, raw)))
    assert doc.attachments["SRX1_inspection.json"][0] == raw
    assert "ENDOFTEXT" in " ".join(page.extract_text() for page in doc.pages)
    assert data["decision_summary"] == brief(result)
    assert json.loads(raw)["metadata"]["study"]["description"] == result.metadata.study.description


def test_streamlit_inspection_reuses_cached_pdf_and_refreshes_for_new_options():
    app_test = pytest.importorskip("streamlit.testing.v1").AppTest
    app = Path(__file__).resolve().parents[1] / "rnaseq_nav" / "ui" / "app.py"
    result = inspect(navigator())
    series = inspect(navigator(), "GSE1")
    with patch("rnaseq_nav.RNASeqNavigator.inspect", return_value=result) as run, \
         patch("rnaseq_nav.usage.tracker.UsageTracker", return_value=None), \
         patch("rnaseq_nav.clients.ena.ENAClient.fetch_run_files", return_value={}), \
         patch("rnaseq_nav.clients.ncbi.NCBIClient.fetch_run_locations", return_value={}):
        at = app_test.from_file(str(app), default_timeout=40).run()
        assert not at.exception
        at.text_input(key="accession_entry").set_value("SRX1").run()
        next(b for b in at.button if b.label == "Assess dataset").click().run()
        assert not at.exception and not at.error
        cached = at.session_state["_report_cache"]
        assert cached["pdf"].startswith(b"%PDF")
        table = next(f.value for f in at.dataframe if "Public in SRA" in f.value.columns)
        assert table["Run"].tolist() == ["SRR11", "SRR12"]
        assert table["Bases"].sum() == json.loads(cached["json"])["decision_summary"]["counts"]["Bases"]
        at.selectbox(key="inspection_section").select("Validation").run()
        assert not at.exception
        assert run.call_count == 1
        assert at.session_state["_report_cache"]["pdf"] == cached["pdf"]
        at.checkbox(key="extra_files").uncheck().run()
        latest = json.loads(at.session_state["_report_cache"]["json"])
        assert not latest["file_evidence"]["requested"] and run.call_count == 1
        at.text_input(key="accession_entry").set_value("GSE1").run()
        assert at.checkbox(key="study_annotations").value
        run.return_value = series
        next(b for b in at.button if b.label == "Assess dataset").click().run()
        assert not at.exception and not at.error
        assert run.call_args.kwargs["enrich_study_biosamples"]
        assert json.loads(at.session_state["_report_cache"]["json"])["accession"] == "GSE1"
        assert at.session_state["_report_cache"]["pdf"] != cached["pdf"]
        at.text_input(key="accession_entry").set_value("SRX1").run()
        assert not at.checkbox(key="extra_samples").value


def test_cli_and_pdf_export_identical_evidence(tmp_path):
    reader = pytest.importorskip("pypdf").PdfReader
    from rnaseq_nav.cli.main import main
    result = inspect(navigator(), "GSE1")
    pdf, data = tmp_path / "a.pdf", tmp_path / "a.json"
    with patch("rnaseq_nav.RNASeqNavigator.inspect", return_value=result) as run:
        main(["inspect", "GSE1", "--email", "test@example.com", "--no-files", "--no-publications",
              "--limit", "10", "--pdf", str(pdf), "--save-json", str(data)])
    assert run.call_args.kwargs["enrich_study_biosamples"]
    assert run.call_args.kwargs["geo_sample_limit"] == 10
    assert reader(pdf).attachments["GSE1_inspection.json"][0] == data.read_bytes()
    assert json.loads(data.read_bytes())["file_evidence"]["requested"] is False
