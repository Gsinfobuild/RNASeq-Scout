"""Preserve sample-scoped design evidence without inventing a study contrast."""
from rnaseq_nav.models import Metadata
from rnaseq_nav.intelligence.design_intelligence import generate_design_insight


def build_sample_design_evidence(records, biosample_evidence=None):
    enriched = {s.biosample_accession: s for s in getattr(biosample_evidence, 'samples', []) or []}
    rows = []
    for record in records:
        m = Metadata()
        m.sample.accession = record.sample_accession
        m.sample.biosample = record.biosample_accession
        m.sample.name = getattr(record, 'sample_name', '')
        m.experiment.title = getattr(record, 'experiment_title', '')
        m.experiment.construction_protocol = getattr(record, 'construction_protocol', '')
        m.sample.attributes = list(getattr(record, 'sample_attributes', []) or [])
        source = enriched.get(record.biosample_accession)
        if source:
            m.sample.attributes.extend(source.attributes)
        insight = generate_design_insight(m)
        row = {
            'sample_accession': record.sample_accession,
            'biosample_accession': record.biosample_accession,
            'experiment_accession': record.experiment_accession,
            'sample_title': getattr(record, 'experiment_title', ''),
            'condition': insight.sample_condition,
            'reported_genotype': '; '.join(dict.fromkeys(a.value for a in m.sample.attributes
                                                        if a.name.lower() == 'genotype')),
            'control': insight.sample_control,
            'treatment': insight.sample_treatment,
            'time_point': insight.sample_time_point,
            'time_context': insight.sample_time_context,
            'review_notes': ' '.join(w for w in insight.warnings if w.startswith('Multiple or ambiguous sample')),
            'age': insight.sample_age,
            'developmental_stage': insight.sample_developmental_stage,
            'replicate_status': insight.sample_replicate_status,
            'source_fields': [
                {'source': record.sample_accession, 'field': a.name, 'value': a.value}
                for a in getattr(record, 'sample_attributes', []) or []
            ] + [
                {'source': record.biosample_accession, 'field': a.name, 'value': a.value}
                for a in getattr(source, 'attributes', []) or []
            ],
            'reported_attributes': '; '.join(dict.fromkeys(f'{a.name}: {a.value}' for a in m.sample.attributes)),
            'interpretation_scope': 'Sample only; groups and independent replication require review',
            'retrieval_status': getattr(source, 'retrieval_status', 'GEO attributes retained' if m.sample.attributes else 'No sample attributes retrieved'),
        }
        rows.append(row)
    return rows
