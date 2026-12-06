from types import SimpleNamespace

import pytest

from rnaseq_nav.evidence import source_enrichment as source
from rnaseq_nav.evidence.publication_context import publication_context, instrument_conflict
from rnaseq_nav.intelligence.interpreter import DatasetInterpreter
from rnaseq_nav.models import Metadata


XML = '''<article><front><article-meta>
<article-id pub-id-type="pmid">12345</article-id>
<title-group><article-title>Example microbiome experiment</article-title></title-group>
</article-meta></front><body><sec><title>Materials and Methods</title>
<sec><title>Animals</title><p>Thirty mice were assigned to three groups: control, infection, and treatment.</p></sec>
<sec><title>Sequencing</title><p>DNA was amplified using 16S rRNA gene primers and sequenced on an Illumina MiSeq.</p></sec>
</sec></body><back><sec><title>Data availability</title><p>Data: PRJNA123456.</p></sec>
<ref-list><ref><mixed-citation>Another dataset PRJNA999999</mixed-citation></ref></ref-list>
</back></article>'''


def metadata():
    return SimpleNamespace(project=SimpleNamespace(accession="PRJNA123456"),
                           study=SimpleNamespace(accession="SRP123456"),
                           experiment=SimpleNamespace(accession="SRX123456", instrument="Illumina MiniSeq",
                                                      library_strategy="AMPLICON", library_source="METAGENOMIC"))


def test_context_keeps_methods_at_study_scope():
    context = publication_context(XML, ["PRJNA123456", "SRR123456"])
    assert context["linked_accessions"] == ["PRJNA123456"]
    assert context["reported_instruments"] == ["Illumina MiSeq"]
    assert len(context["methods_evidence"]) == 2
    assert "sample-group assignments are not established" in context["scope"]
    assert "condition" not in context
    assert "replicate_status" not in context


def test_reference_list_does_not_establish_dataset_link():
    context = publication_context(XML, ["PRJNA999999"])
    assert not context["linked_accessions"]
    assert not context["methods_evidence"]
    assert not context["reported_instruments"]


def test_accession_matching_does_not_match_prefixes():
    assert not publication_context(XML, ["PRJNA12345"])["linked_accessions"]


def test_instrument_outside_methods_is_not_used():
    xml = XML.replace("Materials and Methods", "Discussion")
    assert not publication_context(xml, ["PRJNA123456"])["reported_instruments"]


@pytest.mark.parametrize("instrument", ["Illumina MiSeq", "ILLUMINA MISEQ", "MiSeq", "Illumina", ""])
def test_matching_or_unspecified_instrument_is_not_a_conflict(instrument):
    assert not instrument_conflict(instrument, publication_context(XML, ["PRJNA123456"]))


def test_discrepancy_preserves_run_vs_study_scope():
    message = instrument_conflict(
        "Illumina MiniSeq", publication_context(XML, ["PRJNA123456"]),
        library_strategy="AMPLICON", library_source="METAGENOMIC"
    )
    assert "MiniSeq" in message and "MiSeq" in message
    assert "not a verified run-level error" in message


def test_pmc_fallback_resolves_run_parent_and_reports_conflict(monkeypatch):
    searched = []
    monkeypatch.setattr(source, "_pubmed_ids_for_accession", lambda acc: searched.append(acc) or [])
    monkeypatch.setattr(source, "_pubmed_summaries", lambda ids: [{"pmid": "12345", "title": "Paper"}])
    def fake_get(url, params):
        if url.endswith("esearch.fcgi"):
            assert params["db"] == "pmc"
            return SimpleNamespace(json=lambda: {"esearchresult": {"idlist": ["77777"]}})
        assert params["id"] == "77777"
        return SimpleNamespace(text=XML)
    monkeypatch.setattr(source, "_get", fake_get)
    record = metadata()
    result = source.enrich_source_evidence("SRR123456", metadata=record)
    assert searched == ["PRJNA123456"]
    assert result.publication_count == result.pmc_count == 1
    assert result.source_conflicts
    article = next(item for item in result.items if item.source_type == "Full text")
    assert article.confidence == "Direct"
    assert article.details["linked_accessions"] == ["PRJNA123456"]
    assert record.experiment.instrument == "Illumina MiniSeq"


def test_pubmed_survives_pmc_failure(monkeypatch):
    monkeypatch.setattr(source, "_pubmed_ids_for_accession", lambda acc: ["12345"])
    monkeypatch.setattr(source, "_pubmed_summaries", lambda ids: [{"pmid": "12345", "title": "Paper"}])
    def fail(ids):
        raise ConnectionError("PMC offline")
    monkeypatch.setattr(source, "_pmc_ids_for_pubmed", fail)
    result = source.enrich_source_evidence("SRX123456")
    assert result.publication_count == 1
    assert result.warnings


def test_empty_search_is_distinct_from_failure(monkeypatch):
    monkeypatch.setattr(source, "_pubmed_ids_for_accession", lambda acc: [])
    monkeypatch.setattr(source, "_get", lambda *args: SimpleNamespace(json=lambda: {"esearchresult": {"idlist": []}}))
    result = source.enrich_source_evidence("SRR123456", metadata=metadata())
    assert not result.warnings
    assert "no publication found" in result.retrieval_status
    assert result.searched_accessions == ["PRJNA123456", "SRP123456", "SRX123456", "SRR123456"]


@pytest.mark.parametrize("block", [
    {"linksetdbs": [{"dbto": "pmc", "links": ["777"]}]},
    {"ids": ["1", "2"], "linksetdbs": [{"dbto": "pmc", "links": ["777"]}]},
    {"ids": ["999"], "linksetdbs": [{"dbto": "pmc", "links": ["777"]}]},
])
def test_elink_never_guesses_source_by_order(monkeypatch, block):
    monkeypatch.setattr(source.requests, "get", lambda *args, **kwargs: SimpleNamespace(
        raise_for_status=lambda: None, json=lambda: {"linksets": [block]}))
    assert source._pmc_ids_for_pubmed(["1", "2"]) == {}


def test_host_organism_does_not_imply_host_transcriptome():
    record = Metadata()
    record.sample.organism = "Mus musculus"
    record.experiment.library_source = "METAGENOMIC"
    record.experiment.library_strategy = "AMPLICON"
    summary = DatasetInterpreter().describe(record).summary
    assert "host or sample context" in summary
    assert "16S" not in summary
