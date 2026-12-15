"""Regression tests for provenance, conservative scope and scoring denominators."""
from types import SimpleNamespace
import sys

import pytest

from rnaseq_nav.intelligence.design_intelligence import generate_design_insight
from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.intelligence.suitability import generate_suitability_insight
from rnaseq_nav.models import Metadata, SampleAttribute

original_path = list(sys.path)
try:
    from benchmark.expanded_evaluation import score as evaluation
    from benchmark.expanded_evaluation.reference import assay, expected_fields
finally:
    sys.path[:] = original_path


def experiment():
    meta = Metadata()
    meta.experiment.accession = "SRX123"
    meta.experiment.title = "RNA expression"
    meta.experiment.library_strategy = "RNA_SEQ"
    meta.experiment.library_source = "TRANSCRIPTOMIC"
    meta.experiment.layout = "PAIRED"
    meta.experiment.platform = "ILLUMINA"
    meta.sample.organism = "Mus musculus"
    meta.sample.biosample = "SAMN1"
    meta.run.accession = "SRR1"
    meta.run.public = True
    return meta


def suitability(meta):
    return generate_suitability_insight(meta, SimpleNamespace(), generate_modality_insight(meta))


@pytest.mark.parametrize("evidence", [
    "Each condition included 3 biological replicates.",
    "Every experimental group had two independent biological samples.",
    "Three biological replicates for every time-point.",
    "For each of the 4 treatments, 3 biological replicates were included."
])
def test_indexed_methods_are_available_to_suitability(evidence):
    meta = experiment()
    meta.experiment.package_methods = evidence
    meta.source_records["SRA_package"] = {"accession": "SRX123"}
    result = suitability(meta)
    assert result.overall == "Suitable"
    assert any("indexed SRA" in text for text in result.observed_evidence)


@pytest.mark.parametrize("text", [
    "Each group included 3 technical replicates.",
    "Each group included 1 biological replicate.",
    "We did not have three biological replicates per group.",
    "Each condition included three biological replicates and one biological replicate in another arm.",
    "Three biological replicates per group were planned.",
    "Three biological replicates per group were pooled together.",
    "A total of 3 biological replicates across groups.",
    "A single-cell analysis used three biological replicates per group."
])
def test_ambiguous_replication_is_not_promoted(text):
    meta = experiment()
    meta.experiment.package_methods = text
    assert suitability(meta).overall != "Suitable"


@pytest.mark.parametrize("failure", ["stale_package", "conflicting_protocol", "stale_geo", "study"])
def test_indexed_source_scope(failure):
    meta = experiment()
    text = "Three biological replicates per group."
    if failure == "stale_geo":
        meta.assay_context_evidence = [dict(relationship_verified=True,
            series_description=text, linked_sra_accession="SRX456")]
    elif failure == "study":
        meta.study.description = text
    else:
        meta.experiment.package_methods = text
        if failure == "conflicting_protocol":
            meta.experiment.construction_protocol = "Technical replicates only."
        else:
            meta.source_records["SRA_package"] = {"accession": "SRX456"}
    assert suitability(meta).overall == "Potentially suitable"


def linked():
    meta = experiment()
    meta.assay_context_evidence = [dict(relationship_verified=True,
        linked_sra_accession="SRX123", sample_accession="GSM5")]
    meta.source_records["GSM5"] = dict(Sample_geo_accession=["GSM5"],
        Sample_relation=["SRA: SRX123", "BioSample: SAMN1"],
        Sample_characteristics_ch1=["treatment: exposure A", "time point: 6 h", "biological replicate: 2"])
    return meta


def test_read_only_geo_fallback():
    meta = linked()
    design = generate_design_insight(meta)
    assert design.sample_treatment == "exposure A"
    assert design.sample_time_point == "6 h"
    assert design.sample_replicate_status == "Biological replicate 2"
    assert any("GSM5" in line for line in design.observed_features)
    assert not meta.sample.attributes
    meta.sample.attributes = [SampleAttribute(name="treatment", value="exposure B")]
    assert generate_design_insight(meta).sample_treatment == "exposure B"


@pytest.mark.parametrize("problem", ["sample", "link", "biosample", "multiple", "relation", "unverified"])
def test_geo_fallback_abstains_on_ambiguous_identity(problem):
    meta = linked()
    raw = meta.source_records["GSM5"]
    item = meta.assay_context_evidence[0]
    if problem == "sample":
        raw["Sample_geo_accession"] = ["GSM6"]
    if problem == "link":
        item["linked_sra_accession"] = "SRX1"
    if problem == "biosample":
        meta.sample.biosample = "SAMN2"
    if problem == "multiple":
        meta.assay_context_evidence.append(dict(item, sample_accession="GSM7"))
    if problem == "relation":
        raw["Sample_relation"] = ["SRA: SRX1234"]
    if problem == "unverified":
        item["relationship_verified"] = False
    assert not generate_design_insight(meta).sample_treatment


def test_selection_and_denominators():
    pairs = [("compatible", "compatible", "uncertain"), ("incompatible", "failed", "incompatible"),
             ("compatible", "uncertain", "incompatible")]
    s = evaluation.metric("test", "compatibility", "all", "sra", pairs, "structured")
    assert (s["n"], s["match"], s["failed"], s["abstain_or_blank"]) == (3, 1, 1, 1)
    assert (s["wins"], s["losses"], s["paired_p"]) == (1, 1, 1)
    assert evaluation.paired_p(0, 5) == .0625
    assert evaluation.wilson(0, 0) == ("", "")
    assert evaluation.wilson(10, 10)[0] < 75
    assert evaluation.metric("a", "b", "c", "sra", [])["percent"] == ""


@pytest.mark.parametrize("key", ["study", "accession", "bioproject", "case", "biosample", "gsm"])
def test_overlap_is_fatal(key):
    one = dict(cohort="archive", accession="X", bioproject="P", study="S", case="C", biosample="B", gsm="G")
    two = dict({k:v+"2" for k,v in one.items()}, cohort="additional")
    evaluation.check_partition([one,two])
    two[key] = one[key]
    with pytest.raises(ValueError):
        evaluation.check_partition([one,two])


def test_conflicting_and_sparse_fields():
    result = expected_fields([("age", "5 days"), ("condition","B"), ("group","C"),
                              ("treatment","N/A"), ("replicate","unspecified")])
    assert not any(result.values())
    assert expected_fields([("condition","control"),("is control","no")])["control"] == ""


def test_no_class_from_strategy_or_discovery_arm():
    row = dict(title="", sample_title="", design_description="", construction_protocol="",
               study_title="", library_strategy="RNA_SEQ", discovery_stratum="bulk")
    assert assay(row)[0] == "unresolved"
    row["title"] = "bulk RNA-seq and single-cell RNA sequencing"
    assert assay(row)[0] == "unresolved"


def test_cross_source_labels_are_identified_as_shared():
    row = dict(geo_time="2h", sra_time="2h")
    assert evaluation.label_overlap(row, "time", "geo", "sra") == "same_explicit_label"
    row["sra_time"] = ""
    assert evaluation.label_overlap(row, "time", "geo", "sra") == "no_explicit_label"


def test_blank_review_and_reused_reviewer_are_rejected(tmp_path):
    from benchmark.expanded_evaluation.review import check, write, COLUMNS, adjudicate
    write(tmp_path/"cases.tsv",[dict(case="x")],["case"])
    write(tmp_path/"blank.tsv",[dict(case="x")],COLUMNS)
    with pytest.raises(ValueError, match="incomplete"):
        check(tmp_path/"blank.tsv",{"x"})
    row=dict.fromkeys(COLUMNS,"unresolved")
    row.update(case="x", reviewer_id="same", evidence_url="https://example.org", suitability="out_of_scope")
    for who in "AB":
        write(tmp_path/f"review_{who}.tsv",[row],COLUMNS)
    with pytest.raises(ValueError, match="distinct"):
        adjudicate(tmp_path)
    assert not (tmp_path/"decisions.tsv").exists()


def test_review_conflict_goes_to_third_reader(tmp_path):
    from benchmark.expanded_evaluation.review import write, read, COLUMNS, adjudicate
    write(tmp_path/"cases.tsv",[dict(case="x")],["case"])
    row=dict.fromkeys(COLUMNS,"unresolved")
    row.update(case="x", evidence_url="https://example.org", suitability="out_of_scope")
    for who in "AB":
        write(tmp_path/f"review_{who}.tsv",[dict(row,reviewer_id=who,condition=who)],COLUMNS)
    adjudicate(tmp_path)
    assert not (tmp_path/"decisions.tsv").exists()
    assert list(read(tmp_path/"review_C.tsv"))==["x"]
    write(tmp_path/"third.tsv",[dict(row,reviewer_id="third")],COLUMNS)
    adjudicate(tmp_path,tmp_path/"third.tsv")
    assert read(tmp_path/"decisions.tsv")["x"]["decision"]=="C"


def test_tampered_lock_rejected_without_reading_predictions(tmp_path):
    (tmp_path/"freeze.json").write_text('{"files":{"unexpected":"bogus"}}')
    (tmp_path/"predictions.json").write_text('{}')
    with pytest.raises(ValueError, match="lock schema"):
        evaluation.load(tmp_path,tmp_path)
