import pytest

from rnaseq_nav.intelligence.modality_intelligence import generate_modality_insight
from rnaseq_nav.models import Metadata


def classify(title, protocol='', strategy='RNA_SEQ', geo_protocol=''):
    metadata=Metadata()
    experiment=metadata.experiment
    experiment.library_strategy=strategy
    experiment.library_source='TRANSCRIPTOMIC'
    experiment.title=title
    experiment.construction_protocol=protocol
    if geo_protocol:
        metadata.assay_context_evidence=[dict(relationship_verified=True,sample_title=title,sample_protocol=geo_protocol)]
    return generate_modality_insight(metadata)


@pytest.mark.parametrize(('title','protocol','strategy','label'), [
    ('Iso-Seq sample A','','FL_CDNA','Long-read RNA sequencing'),
    ('GSM123: untreated Ribosome Profiling, rep1','','RNA_SEQ','Ribosome profiling'),
    ('GSM123: mRNAseq input','Ribosome protected fragments were prepared in another assay.','RNA_SEQ','RNA-seq'),
    ('Sample A','Small RNA libraries were produced using the Illumina library kit.','RNA_SEQ','Small RNA sequencing'),
    ('Sample A','Each fraction was subjected to iCLIP.','RNA_SEQ','RNA enrichment sequencing'),
    ('PacBio Iso-Seq sample','','OTHER','Long-read RNA sequencing'),
    ('Size-selected small RNA library','','RNA_SEQ','Small RNA sequencing'),
    ('Footprint library','Ribosome-Protected Footprint Isolation and Ribo-seq Library Construction.','OTHER','Ribosome profiling'),
    ('Enrichment library','CLIP-seq libraries were prepared according to the manufacturer.','RNA_SEQ','RNA enrichment sequencing'),
])
def test_sample_scoped_assay_evidence(title,protocol,strategy,label):
    assert classify(title,protocol,strategy).modality==label


@pytest.mark.parametrize(('title','protocol','label'), [
    ('single cells 24h',"single cells: 10X Chromium 3' end v2; bulk: TruSeq Stranded Total RNA",'Single-cell RNA-seq'),
    ('Beta cell 119','Single islet cells were captured with C1 Integrated Fluidic Circuit.','Single-cell RNA-seq'),
    ('RRMS library','Single-nucleus capture was performed with Chromium.','Single-nucleus RNA-seq'),
    ('Whole ovarian tissue','For bulk-RNA sequencing ovaries were pooled. For single-cell RNA-seq, 10X chemistry was used.','RNA-seq'),
    ('Nuclear sample','RNA was obtained from single nuclei using Fluidigm C1.','Single-nucleus RNA-seq'),
    ('Nuclear sample','Single-nuclei experiments were performed using the 10x Genomics kit to encapsulate nuclei and amplify cDNA.','Single-nucleus RNA-seq'),
    ('Sorted cells',"Chromium Single Cell 3’ Library & Gel Bead Kit v3.1 and Chromium Single Cell 3’ Chip were used.",'Single-cell RNA-seq'),
    ('RNA pool',"Chromium Single Cell 3’ Library & Gel Bead Kit is mentioned.",'RNA-seq'),
])
def test_verified_geo_assay_preparation(title,protocol,label):
    result=classify(title,geo_protocol=protocol)
    assert result.modality==label
