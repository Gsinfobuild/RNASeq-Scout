"""Regression tests for evidence scope, retrieval and compatible controls."""
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from rnaseq_nav.discovery.dataset_discovery import DatasetDiscovery
from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.models import Metadata
from rnaseq_nav.parsers.sra_parser import SRAParser


def sample(title="donor 2", protocol="", strategy="RNA_SEQ"):
    m = Metadata()
    e = m.experiment
    e.accession = "SRX1234"
    e.title = title
    e.library_source = "TRANSCRIPTOMIC"
    e.library_strategy = strategy
    e.construction_protocol = protocol
    return m


def linked(m, verified=True, relation="SRX1234", **kwargs):
    m.assay_context_evidence.append(dict(sample_accession="GSM101", relationship_verified=verified,
        linked_sra_accession=relation, **kwargs))
    return m


@pytest.mark.parametrize("title,protocol,expected", [
    ("WT_rpf_rep2", "Ribosome footprints were isolated.", "Ribosome profiling"),
    ("cell type A", "Ribo-seq libraries were constructed with a small RNA library prep kit.", "Ribosome profiling"),
    ("sample 2 CLIPseq", "", "RNA enrichment sequencing"),
    ("pooled cells [MeRIP-seq]", "", "RNA enrichment sequencing"),
    ("TruSeq targeted RNA sequencing", "", "Targeted RNA sequencing"),
    ("sequence run; Single-cell RNA-seq of donor cells", "", "Single-cell RNA-seq"),
    ("Multiome single-nucleus RNA-seq donor", "", "Single-nucleus RNA-seq"),
    ("TCR expression after treatment", "", "RNA-seq"),
    ("negative control", "No Ribo-seq libraries were constructed.", "RNA-seq"),
    ("donor cells", "The companion library used TempO-Seq.", "RNA-seq"),
    ("GSM12: mRNA_rep1; mouse; RNA-Seq", "Ribosome profiling and RNA-seq were performed.", "RNA-seq"),
    ("WT_input", "The other arm used CLIP-seq.", "RNA-seq"),
    ("bulk", "RNA-seq with rRNA depletion.", "RNA-seq"),
])
def test_indexed_assay(title, protocol, expected):
    m = sample(title, protocol)
    assert generate_modality_insight(m).modality == expected


def test_package_recovery_preserves_summary_and_provenance():
    m = sample(protocol="See package")
    client = Mock()
    client.fetch_experiment_methods.return_value = "Libraries were prepared using TempO-Seq."
    discovery = SimpleNamespace(client=client)
    for _ in range(2):
        DatasetDiscovery.recover_library_methods(discovery, m)
    client.fetch_experiment_methods.assert_called_once_with("SRX1234")
    result = generate_modality_insight(m)
    assert m.experiment.construction_protocol == "See package"
    assert m.experiment.package_methods == client.fetch_experiment_methods.return_value
    assert result.modality == "Targeted RNA sequencing"
    assert any("SRX1234 SRA package methods" in s and "TempO-Seq" in s for s in result.observed_evidence)


@pytest.mark.parametrize("strategy", ["WGS", "ATAC_SEQ", "RIP_SEQ"])
def test_no_package_recovery_for_dedicated_strategy(strategy):
    m = sample(strategy=strategy)
    client = Mock()
    DatasetDiscovery.recover_library_methods(SimpleNamespace(client=client), m)
    client.fetch_experiment_methods.assert_not_called()


def test_verified_sample_saves_lookup_and_preserves_experiment_scope():
    m = linked(sample(), sample_protocol="Small RNA libraries were constructed using a dedicated kit.")
    client = Mock()
    DatasetDiscovery.recover_library_methods(SimpleNamespace(client=client), m)
    client.fetch_experiment_methods.assert_not_called()
    result = generate_modality_insight(m)
    assert result.modality == "Small RNA sequencing"
    assert any("GSM101 protocol" in s for s in result.observed_evidence)


@pytest.mark.parametrize("verified,relation", [(False, "SRX1234"), (True, "SRX9999")])
def test_unverified_or_stale_link_cannot_override_library(verified, relation):
    m = linked(sample(), verified, relation, sample_protocol="Libraries were prepared for snRNA-seq.")
    assert generate_modality_insight(m).rna_seq_compatible is True


def test_project_name_cannot_supply_specialist_label():
    m = sample()
    m.study.title = "Ribo-seq and TempO-Seq in matched tissues"
    linked(m, series_title="Single-cell RNA-seq")
    assert generate_modality_insight(m).rna_seq_compatible is True


def test_multiple_preparations_without_a_library_assignment_abstains():
    m = sample(protocol="Ribo-seq and snRNA-seq libraries were prepared.")
    result = generate_modality_insight(m)
    assert result.rna_seq_compatible is None
    assert result.compatibility_status == "Uncertain"


def test_library_name_is_preserved_from_sra():
    xml = ('<Experiment acc="SRX1234"/><Library_descriptor><LIBRARY_NAME>donor_RiboSeq_rep2</LIBRARY_NAME>'
           '<LIBRARY_STRATEGY>RNA_SEQ</LIBRARY_STRATEGY></Library_descriptor>')
    m = SRAParser().parse(xml, '<Run acc="SRR123"/>')
    assert m.experiment.library_name == "donor_RiboSeq_rep2"
    assert generate_modality_insight(m).modality == "Ribosome profiling"


@pytest.mark.parametrize("strategy", ["RNA_SEQ", "OTHER", "RIP_SEQ"])
def test_fragmented_input_is_distinct_from_a_conventional_control(strategy):
    m = sample("MeRIP-seq input", "Fragmented RNA was saved as input.", strategy)
    assert generate_modality_insight(m).rna_seq_compatible is False


def test_generic_rna_label_cannot_hide_a_dedicated_protocol():
    m = sample("RNA-seq", "Ribosome footprints were isolated and sequenced.")
    assert generate_modality_insight(m).modality == "Ribosome profiling"


def test_mixed_title_alone_needs_review():
    m = sample("Ribosome profiling and RNA-seq of tissue")
    assert generate_modality_insight(m).rna_seq_compatible is None


def test_verified_comparator_is_traceable():
    m = sample(protocol="Bulk RNA-seq and snRNA-seq libraries were prepared.")
    linked(m, sample_description="Bulk RNA-seq")
    result = generate_modality_insight(m)
    assert result.rna_seq_compatible is True
    assert any("GSM101 description" in line for line in result.observed_evidence)


def test_project_mixed_methods_and_unverified_comparator_abstain():
    m = sample(protocol="Bulk RNA-seq and snRNA-seq libraries were prepared.")
    linked(m, verified=False, sample_description="Bulk RNA-seq")
    assert generate_modality_insight(m).rna_seq_compatible is None


def test_verified_input_without_preparation_does_not_default_to_bulk():
    m = sample("MeRIP-Seq")
    m.experiment.library_name = "normal_input"
    assert generate_modality_insight(m).rna_seq_compatible is None


def test_explicit_genomic_panel_is_incompatible_without_an_rna_subtype():
    m = sample("AmpliSeq", strategy="OTHER")
    m.experiment.library_source = "GENOMIC"
    result = generate_modality_insight(m)
    assert (result.rna_seq_compatible, result.workflow_family) == (False, "amplicon")


def test_paired_companion_is_not_itself_a_footprint_library():
    m = sample("RNA-seq library paired with a ribosome profiling library", "Ribosome profiling protocol")
    assert generate_modality_insight(m).rna_seq_compatible is None


def test_verified_mrna_description_and_matched_label_outweigh_protocol_reference():
    m = sample("RNAseq tissue replicate", "Ribosome profiling protocol as described previously.")
    linked(m, sample_description="total mRNA")
    assert generate_modality_insight(m).rna_seq_compatible is True
