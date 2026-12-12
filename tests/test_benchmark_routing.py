import pytest

from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.intelligence.suitability import _replication_unestablished
from rnaseq_nav.models import Metadata


def experiment(strategy='RNA_SEQ', title='GSM123: tissue expression', protocol='', geo=None):
    metadata = Metadata()
    metadata.experiment.title = title
    metadata.experiment.library_strategy = strategy
    metadata.experiment.library_source = 'TRANSCRIPTOMIC'
    metadata.experiment.construction_protocol = protocol
    if geo:
        metadata.assay_context_evidence = [dict(relationship_verified=True, sample_title=title, **geo)]
    return generate_modality_insight(metadata)


@pytest.mark.parametrize('protocol', [
    'RNA was extracted from pooled tissue with the NEBNext Single Cell/Low Input RNA Library Prep Kit.',
    'A single-cell suspension was prepared before extracting total RNA from pooled cells.',
    'Single cell ATAC-seq libraries were produced from freshly isolated nuclei.',
    'Libraries were prepared with an adapted single-cell mRNA seq protocol of CEL-Seq. Samples were barcoded.',
])
def test_geo_preparative_wording_does_not_change_indexed_bulk_assay(protocol):
    assert experiment(geo={'sample_protocol':protocol}).rna_seq_compatible is True


def test_verified_microwell_geo_recovers_cell_assay():
    result = experiment(geo={'sample_protocol':'Library preparations used Microwell-seq.'})
    assert (result.modality,result.rna_seq_compatible)==('Single-cell RNA-seq',False)


def test_linked_nuclear_assay_retains_its_subtype():
    result = experiment(geo={'sample_protocol':'The library used a 10x single-nuclei RNA sequencing workflow.'})
    assert (result.modality,result.rna_seq_compatible)==('Single-nucleus RNA-seq',False)


@pytest.mark.parametrize(('strategy','title'), [
    ('RNA_SEQ','Direct RNA sequencing of a yeast sample'),
    ('RNA_SEQ','Ribo-Seq sample A'),
    ('RNA_SEQ','HeLa small RNA seq'),
    ('RIBO_SEQ','Sample A'),
    ('RIP_SEQ','FLAG IP replicate 3'),
    ('TARGETED_CAPTURE','Targeted RNA panel'),
])
def test_supported_specialized_workflow_does_not_route_to_bulk(strategy,title):
    result=experiment(strategy,title)
    assert result.rna_seq_compatible is False
    assert result.workflow_family=='specialized_rna'


def test_rip_input_requires_sample_level_resolution():
    result=experiment('RIP_SEQ','GSM123: WT_input_rep2')
    assert result.rna_seq_compatible is None


def test_rip_input_with_conventional_preparation_can_route_to_bulk():
    result=experiment('RIP_SEQ','GSM123: WT_input_rep2',
                      'The input used the stranded total RNA sequencing library kit.')
    assert (result.modality,result.rna_seq_compatible)==('RNA-seq',True)


def test_rip_input_with_parallel_fragment_selection_stays_specialized():
    result=experiment('RIP_SEQ','GSM123: WT_input_rep2',
                      'Input samples were digested in parallel and used a small RNA kit.')
    assert result.rna_seq_compatible is False


def test_explicit_bulk_sample_title_survives_a_mixed_geo_protocol():
    result=experiment(title='GSM123: donor_EC_bulkRNA-seq',
                      geo={'sample_protocol':'The study used 10x Genomics Single Cell 3\' Gene Expression.'})
    assert result.rna_seq_compatible is True


def test_indexed_bulk_and_cell_library_protocol_conflict_remains_uncertain():
    result=experiment(title='Bulk RNA-seq from tissue',protocol='Single-cell RNA-seq libraries were prepared.')
    assert result.rna_seq_compatible is None


def test_single_run_lack_of_biological_replicates_is_a_design_gap():
    assert _replication_unestablished('biological replicate status is not established by this information alone')
    assert not _replication_unestablished('replicate c is explicitly identified, but biological or technical replicate status is not established')
