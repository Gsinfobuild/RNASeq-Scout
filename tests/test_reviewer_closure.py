from types import SimpleNamespace

import pytest

from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.intelligence.suitability import generate_suitability_insight
from rnaseq_nav.models import Metadata


def make_metadata(title, protocol="", strategy="RNA_SEQ", source="TRANSCRIPTOMIC"):
    metadata = Metadata()
    metadata.experiment.title = title
    metadata.experiment.construction_protocol = protocol
    metadata.experiment.library_strategy = strategy
    metadata.experiment.library_source = source
    metadata.experiment.platform = "ILLUMINA"
    metadata.experiment.layout = "PAIRED"
    metadata.sample.organism = "Mus musculus"
    metadata.run.accession = "SRR1234"
    return metadata


@pytest.mark.parametrize(("title", "protocol", "strategy", "source", "expected"), [
    ("Ribosome profiling", "Polysome extraction was used for the indexed library.", "OTHER", "OTHER", "Ribosome profiling"),
    ("Sample: VDJ", "Constructed with the V(D)J Enrichment Kit.", "RNA_SEQ", "TRANSCRIPTOMIC", "Targeted immune repertoire sequencing"),
    ("Sample A", "Sequenced using the Ion AmpliSeq Transcriptome Human Gene Expression Panel.", "RNA_SEQ", "TRANSCRIPTOMIC", "Targeted RNA sequencing"),
    ("Bulk RNA-seq", "The companion library used Ion AmpliSeq Transcriptome Sequencing.", "RNA_SEQ", "TRANSCRIPTOMIC", "RNA-seq"),
    ("Input RNA-seq", "Captured material was sequenced with AmpliSeq Transcriptome Sequencing.", "RNA_SEQ", "TRANSCRIPTOMIC", "RNA-seq"),
])
def test_indexed_library_scope(title, protocol, strategy, source, expected):
    metadata = make_metadata(title, protocol, strategy, source)
    assert generate_modality_insight(metadata).modality == expected


@pytest.mark.parametrize("verified", [False, True])
def test_targeted_protocol_requires_verified_geo_link(verified):
    metadata = make_metadata("Transcriptomics")
    metadata.assay_context_evidence = [{
        "relationship_verified": verified,
        "sample_protocol": "Indexed material went through Ion AmpliSeq Transcriptome Sequencing.",
    }]
    modality = generate_modality_insight(metadata)
    assert modality.rna_seq_compatible is not verified


@pytest.mark.parametrize(("protocol", "run_public", "run_accession", "expected"), [
    ("We sequenced three independent biological replicates per group.", True, "SRR1234", "Suitable"),
    ("We sequenced three technical replicates per group.", True, "SRR1234", "Potentially suitable"),
    ("Biological replicate 2 was sequenced.", True, "SRR1234", "Potentially suitable"),
    ("Up to three biological replicates per group were planned.", True, "SRR1234", "Potentially suitable"),
    ("Three biological replicates per group were sequenced.", False, "SRR1234", "Insufficient information"),
    ("Three biological replicates per group were sequenced.", True, "", "Potentially suitable"),
    ("Three biological replicates per group were sequenced by single-cell RNA-seq.", True, "SRR1234", "Potentially suitable"),
])
def test_suitability_requires_documented_biological_units_and_addressable_run(
    protocol, run_public, run_accession, expected
):
    metadata = make_metadata("RNA transcript profiling", protocol)
    metadata.run.public = run_public
    metadata.run.accession = run_accession
    design = SimpleNamespace(replicate_information="Replicate 2; type unspecified")
    modality = generate_modality_insight(metadata)
    result = generate_suitability_insight(metadata, design, modality)
    assert result.overall == expected


def test_suitability_preserves_uncertainty_without_design_assessment():
    metadata = make_metadata("RNA transcript profiling")
    modality = generate_modality_insight(metadata)
    assert generate_suitability_insight(metadata, None, modality).overall == "Potentially suitable"
