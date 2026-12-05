from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from rnaseq_nav.models import Metadata, StudyExperiment, SampleAttribute
from rnaseq_nav.parsers.geo_parser import GEOParser
from rnaseq_nav.discovery.dataset_discovery import DatasetDiscovery
from rnaseq_nav.normalization.normalizer import MetadataNormalizer
from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.intelligence.interpreter import DatasetInterpreter
from rnaseq_nav.intelligence.sample_evidence import build_sample_design_evidence
from rnaseq_nav.intelligence.reanalysis_readiness import generate_reanalysis_readiness
from rnaseq_nav.intelligence.design_intelligence import generate_design_insight
from rnaseq_nav.intelligence.analysis_planner import generate_analysis_plan
from rnaseq_nav.evidence.source_enrichment import _repository_for
from rnaseq_nav.navigator import RNASeqNavigator
from rnaseq_nav.clients.geo import GEOClient


@pytest.mark.parametrize('label,expected', [('scRNA-seq','Single-cell RNA-seq'), ('snRNA-seq','Single-nucleus RNA-seq')])
def test_trailing_geo_assay_label_controls_report_and_plan(label, expected):
    m=Metadata(); m.experiment.title=f'Parasite study [{label}]'; m.experiment.library_strategy='RNA_SEQ'
    insight=generate_modality_insight(m)
    assert insight.modality==expected and insight.rna_seq_compatible is False
    description=DatasetInterpreter().describe(m, insight)
    assert 'bulk' not in description.summary.lower()
    assert description.title==m.experiment.title
    plan=generate_analysis_plan(m,None,generate_design_insight(m),None,insight)
    assert expected in plan.workflow
    assert plan.quantification != 'featureCounts'


def test_bulk_and_single_cell_title_conflict_abstains():
    m=Metadata(); m.experiment.title='Bulk and single-cell libraries [scRNA-seq]';m.experiment.library_strategy='RNA_SEQ'
    assert generate_modality_insight(m).rna_seq_compatible is None


def test_structured_single_cell_source_is_used_without_title_hint():
    m=Metadata();m.experiment.title='AP2-O5-KD-1';m.experiment.library_strategy='RNA_SEQ'
    m.experiment.library_source='TRANSCRIPTOMIC_SINGLE_CELL'
    assert generate_modality_insight(m).modality=='Single-cell RNA-seq'


def test_geo_protocols_platform_and_project_are_preserved():
    text='''!Sample_geo_accession = GSM1
!Sample_title = donor 1
!Sample_relation = BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA123
!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1
!Sample_platform_id = GPL1
!Sample_instrument_model = Illumina NovaSeq 6000
!Sample_library_source = transcriptomic single cell
!Sample_extract_protocol_ch1 = Chromium libraries were prepared.
!Sample_characteristics_ch1 = genotype: AP2 knockdown
!Sample_supplementary_file = https://example.org/counts.mtx.gz
'''
    m=GEOParser().parse(text)
    assert m.project.accession=='PRJNA123'
    assert m.experiment.platform=='ILLUMINA'
    assert m.experiment.construction_protocol=='Chromium libraries were prepared.'
    assert m.experiment.accession=='SRX1'
    assert any(a.name=='genotype' for a in m.sample.attributes)
    assert any(a.name=='supplementary_file' for a in m.sample.attributes)


def discovery():
    d=DatasetDiscovery(email='test@example.org')
    d.geo_client=Mock(); d.client=Mock()
    return d


SERIES='!Series_geo_accession = GSE1\n!Series_sample_id = GSM1\n!Series_sample_id = GSM2'
SAMPLE='''!Sample_geo_accession = GSM1
!Sample_relation = SRA: SRX1
!Sample_library_strategy = RNA-Seq
!Sample_characteristics_ch1 = treatment: GlcN treatment
'''
SUMMARY={'ExpXml':'<Experiment acc="SRX1"/><Library_descriptor><LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT></Library_descriptor>',
         'Runs':'<Run acc="SRR1"/>'}


def test_failed_geo_sample_does_not_discard_other_samples():
    d=discovery();d.geo_client.fetch.side_effect=[SERIES,SAMPLE,RuntimeError('timeout')]
    context=d.fetch_geo_study('GSE1')
    assert len(context['study_experiments'])==1
    assert context['retrieval_failures'][0]['accession']=='GSM2'
    assert context['study_experiments'][0].sample_attributes[0].value=='GlcN treatment'


def test_geo_link_route_fetches_sra_experiment_not_gse_as_sra_study():
    d=discovery();d.geo_client.fetch.side_effect=[SERIES.replace('\n!Series_sample_id = GSM2',''),SAMPLE]
    d.client.fetch.return_value=[SUMMARY]
    result=d.fetch_linked_sra_records('GSE1')
    d.client.fetch.assert_called_once_with('SRX1')
    assert result['run_count']==1
    assert result['retrieval_scope']=='geo_sample_links'


def test_failed_sra_links_report_unknown_not_zero():
    d=discovery();d.geo_client.fetch.side_effect=[SERIES.replace('\n!Series_sample_id = GSM2',''),SAMPLE]
    d.client.fetch.side_effect=RuntimeError('offline')
    result=d.fetch_linked_sra_records('GSE1')
    assert result['run_count'] is None
    assert result['retrieval_errors']


def test_geo_linked_layout_and_runs_are_retained():
    d=discovery();d.geo_client.fetch.side_effect=[SERIES.replace('\n!Series_sample_id = GSM2',''),SAMPLE]
    d.client.fetch.return_value=[SUMMARY]
    context=d.fetch_geo_study('GSE1',resolve_sra=True)
    record=context['study_experiments'][0]
    assert record.run_accessions==['SRR1']
    assert record.layout=='PAIRED'


def test_specific_run_is_not_replaced_with_first_run():
    d=discovery();d.client.fetch.return_value=[dict(SUMMARY,Runs='<Run acc="SRR1"/><Run acc="SRR2" total_spots="3"/>')]
    assert d.fetch('SRR2').run.accession=='SRR2'
    with pytest.raises(ValueError,match='requested run'):
        d.fetch('SRR3')


def test_sample_annotations_are_not_promoted_to_study_groups():
    record=StudyExperiment(sample_accession='GSM1',experiment_title='AP2-KD-1',
        sample_attributes=[SampleAttribute(name='genotype',value='AP2 knockdown'),
                           SampleAttribute(name='treatment',value='GlcN treatment')])
    row=build_sample_design_evidence([record])[0]
    assert row['reported_genotype']=='AP2 knockdown'
    assert row['treatment']=='GlcN treatment'
    assert 'genotype: AP2 knockdown' in row['reported_attributes']
    assert not row['replicate_status']


def test_unestablished_replication_is_not_positive_evidence():
    m=Metadata();m.experiment.library_strategy='WGS';m.run.accession='ERR1'
    result=generate_reanalysis_readiness(m,generate_modality_insight(m),generate_design_insight(m),None)
    assert not any('Replicate information is available' in x for x in result.observed_evidence)


@pytest.mark.parametrize('accession',['ERX1','ERR1','DRX1','DRR1'])
def test_international_accessions_have_repository_provenance(accession):
    assert _repository_for(accession)=='NCBI SRA'


def test_partial_geo_metadata_does_not_fill_missing_library_source():
    nav=RNASeqNavigator(email='test@example.org')
    m=Metadata()
    context={'study_experiments':[StudyExperiment(library_source='TRANSCRIPTOMIC_SINGLE_CELL'),StudyExperiment()],
             'retrieval_failures':[]}
    assert not nav._merge_geo_study_evidence(m,context).experiment.library_source


def test_geo_pipeline_with_both_enrichment_options_does_not_require_series_biosample(monkeypatch):
    import rnaseq_nav.evidence.source_enrichment as source
    monkeypatch.setattr(source, 'enrich_source_evidence', lambda accession, **kwargs: None)
    nav=RNASeqNavigator(email='test@example.org')
    m=Metadata();m.study.accession='GSE1';m.experiment.title='Parasite study [scRNA-seq]'
    record=StudyExperiment(sample_accession='GSM1',experiment_accession='SRX1',
        library_strategy='RNA-Seq',library_source='transcriptomic single cell',
        platform='ILLUMINA',instrument='NovaSeq 6000',layout='PAIRED',run_accessions=['SRR1'],
        sample_attributes=[SampleAttribute(name='treatment',value='GlcN treatment')])
    nav.fetch=Mock(return_value=m)
    nav.discovery.fetch_geo_study=Mock(return_value={'metadata':m,'study_experiments':[record],
        'retrieval_failures':[], 'sra_resolution_attempted':True})
    result=nav.inspect('GSE1',enrich_biosample=True,enrich_study_biosamples=True)
    assert result.success,result.error
    assert result.modality_insight.modality=='Single-cell RNA-seq'
    assert result.metadata.experiment.layout=='PAIRED'
    assert result.experiment_at_glance.run_count==1
    assert result.sample_design_evidence[0]['treatment']=='GlcN treatment'
    nav.discovery.fetch_geo_study.assert_called_once()


def test_optional_biosample_failure_retains_main_inspection(monkeypatch):
    import rnaseq_nav.evidence.source_enrichment as source
    import rnaseq_nav.navigator as navigator
    monkeypatch.setattr(source,'enrich_source_evidence',lambda accession, **kwargs: None)
    def fail(*args):
        raise RuntimeError('temporary timeout')
    monkeypatch.setattr(navigator,'enrich_sample_from_biosample',fail)
    nav=RNASeqNavigator(email='test@example.org');m=Metadata()
    m.sample.biosample='SAMN1';m.experiment.library_strategy='WGS'
    nav.fetch=Mock(return_value=m)
    result=nav.inspect('ERX1',enrich_biosample=True)
    assert result.success,result.error
    assert result.modality_insight.rna_seq_compatible is False
    assert 'temporary timeout' in result.retrieval_warnings[0]


@pytest.mark.parametrize('text',['<html>Repository unavailable</html>','!Sample_geo_accession = GSM999'])
def test_geo_wrong_or_html_response_cannot_be_success(monkeypatch,text):
    response=Mock(text=text)
    monkeypatch.setattr('rnaseq_nav.clients.geo.requests.get',lambda *a,**kw: response)
    with pytest.raises(RuntimeError,match='did not identify requested accession'):
        GEOClient().fetch('GSM1')


def test_single_nucleus_refines_broad_cell_source():
    m=Metadata();m.experiment.library_strategy='RNA_SEQ'
    m.experiment.title='Donor nuclei [snRNA-seq]'
    m.experiment.library_source='TRANSCRIPTOMIC_SINGLE_CELL'
    assert generate_modality_insight(m).modality=='Single-nucleus RNA-seq'


def test_mixed_geo_assays_do_not_receive_one_bulk_workflow():
    m=Metadata();m.experiment.library_strategy='RNA_SEQ'
    m.study_experiments=[
        StudyExperiment(library_strategy='RNA-Seq',experiment_title='bulk RNA-seq'),
        StudyExperiment(library_strategy='RNA-Seq',library_source='transcriptomic single cell')]
    insight=generate_modality_insight(m)
    assert insight.rna_seq_compatible is None
    assert insight.modality=='Mixed or unresolved study assays'
    assert generate_analysis_plan(m,None,None,None,insight).quantification=='Not established'


def test_failed_geo_sample_does_not_establish_series_strategy():
    nav=RNASeqNavigator(email='test@example.org'); m=Metadata()
    context={'study_experiments':[StudyExperiment(library_strategy='RNA-Seq')],
             'retrieval_failures':[{'accession':'GSM2','error':'timeout'}]}
    assert not nav._merge_geo_study_evidence(m,context).experiment.library_strategy
