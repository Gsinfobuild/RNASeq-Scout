"""Create separate, prediction-blinded reviewer packets from frozen sources."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path

from collect import atomic, jsonfile, tsv
from run import read_jsonl, read_tsv


REVIEW_FIELDS = ['case_id', 'accession', 'bioproject', 'sra_study', 'evidence_file', 'exact_assay', 'modality_group',
                 'bulk_compatibility', 'bulk_suitability', 'modality_evidence', 'compatibility_evidence',
                 'suitability_evidence', 'prior_exposure', 'reviewer_id', 'review_date', 'notes']
ADMIN_FIELDS = ['case_id', 'accession', 'endpoint', 'reference', 'reviewer_id', 'evidence_note',
                'adjudication_status', 'reviewer_1_label', 'reviewer_2_label', 'prior_exposure']
ENDPOINTS = ('modality_group', 'bulk_compatibility', 'bulk_suitability')
INSTRUCTIONS = """# RNASeq-Scout metadata benchmark reviewer instructions

Review each assigned experiment independently. The worksheet contains one row per experiment and an evidence file for each row. The experiment represents one deposited assay within the named BioProject. Use the experiment-level evidence to assign modality. Use the parent project or paper to resolve ambiguity only when the methods apply to the indexed experiment.

Enter the assay name that the evidence supports in `exact_assay`. Record the source accession, field or passage for each of the three decisions. If the packet cannot resolve a case, follow its links to linked project records, sample metadata, or the publication methods. Keep a citation for any additional evidence. Contact the study coordinator separately if a record needs escalation.

## Modality group

| Worksheet value | When to use it |
| --- | --- |
| `bulk_rna` | Conventional short-read sequencing of pooled RNA for transcriptome-wide gene expression. Both poly(A) enrichment and ribosomal RNA depletion can qualify. |
| `cell_resolved_rna` | RNA profiles associated with individual cells or nuclei. Specify which if supported. A single-cell suspension can also be used to prepare a pooled sample, so use evidence about the actual assayed library. |
| `small_or_noncoding_rna` | A dedicated small or noncoding RNA assay, such as miRNA or piRNA profiling. |
| `other_specialized_rna` | Targeted transcript panels, RNA-binding or modification enrichment, ribosome footprint sequencing, long-read or direct RNA transcript sequencing, and other RNA assays outside the conventional workflow. |
| `other_assay` | Evidence establishes a different assay outside the RNA workflow. |
| `unresolved` | Evidence is incomplete, ambiguous or genuinely conflicting. Explain conflicting evidence in `notes`. |

## Conventional bulk workflow compatibility

Use `compatible` when the indexed experiment supports the conventional short-read, gene-level bulk RNA-seq workflow. Use `incompatible` when the assay requires a different workflow. Use `uncertain` when the available evidence leaves applicability unresolved. Consider the strategy, source, selection, experiment protocol, and evidence specific to the indexed sample. Distinguish technical compatibility from whether the metadata support useful reanalysis.

## Metadata-supported suitability

For a compatible case, assess whether the public metadata provide a basis to plan gene-level reanalysis of the indexed dataset. Consider the accessible linked run, assay and organism, sample context, and evidence defining its role in the study. Review involves metadata only. Differential expression, read quality and the validity of a particular biological contrast require further evidence.

- `suitable` when the evidence supports the workflow, the run and sample are identifiable, and the relevant study context is documented well enough to plan reanalysis.
- `potentially_suitable` when core technical evidence is present and an important sample or design detail remains open.
- `insufficient_information` when key technical or sample information needed even to plan reanalysis is unavailable.
- `out_of_scope` when the indexed assay is incompatible with the conventional workflow.
- `uncertain` when conventional workflow compatibility is uncertain.

## Record and return the review

Enter `none`, `accession_seen`, `prior_tool_output_seen`, or `unsure` in `prior_exposure`. Describe any prior exposure in `notes`. Enter your assigned reviewer code and the date in `YYYY-MM-DD` format for each completed row. Keep the case IDs, accessions, and all rows. Keep your worksheet private until independent review is complete. Return it to the study coordinator for adjudication.

The evidence files show repository text. Their values may include submitter shorthand, omitted fields or contradictory statements. Preserve these distinctions in the worksheet.
"""
GEO_LINE = re.compile(r'^!(?:Sample_(?:geo_accession|title|source_name_ch\d+|organism_ch\d+|characteristics_ch\d+|extract_protocol_ch\d+|library_strategy|library_source|library_selection|relation|description|series_id)|'
                      r'Series_(?:geo_accession|title|summary|overall_design|pubmed_id))\s*=\s*', re.M)


def evidence_text(record, geo_dir):
    accession, case_id = (record[key] for key in ('accession', 'case_id'))
    prj, study, biosample = (record[key] for key in ('bioproject', 'sra_study', 'biosample'))
    lines = [f'{case_id} | {accession}', '', f'SRA experiment: https://www.ncbi.nlm.nih.gov/sra/{accession}',
             f'ENA experiment: https://www.ebi.ac.uk/ena/browser/view/{accession}',
             f'BioProject: https://www.ncbi.nlm.nih.gov/bioproject/{prj}',
             f'SRA study: https://www.ncbi.nlm.nih.gov/sra/{study}']
    if re.fullmatch(r'SAM(?:N|EA|D)\d+', biosample):
        lines.append(f'BioSample: https://www.ncbi.nlm.nih.gov/biosample/{biosample}')
    lines += ['', 'SRA experiment and study metadata']
    for key, heading in [('title', 'Experiment title'), ('study_title', 'Study title'), ('study_abstract', 'Study abstract'),
                         ('design_description', 'Experiment design description'), ('construction_protocol', 'SRA library construction protocol'),
                         ('ena_library_protocol', 'ENA library construction protocol'), ('organism', 'Sample organism'),
                         ('library_strategy', 'Library strategy'), ('library_source', 'Library source'),
                         ('library_selection', 'Library selection'), ('library_layout', 'Layout'), ('sample_title', 'Sample title')]:
        value = record.get(key, '')
        if key == 'ena_library_protocol' and ' '.join(value.split()) == ' '.join(record['construction_protocol'].split()):
            continue
        if value:
            lines += ['', heading, value]
    if record['run_accessions']:
        lines += ['', 'Linked run accessions', ', '.join(record['run_accessions'])]
    if record['sample_attributes']:
        lines += ['', 'Submitted sample attributes']
        lines += [f'{item["tag"]} = {item["value"]} {item["units"]}'.rstrip() for item in record['sample_attributes']
                  if item['tag'] and not re.search(r'contact|e-mail|phone|address', item['tag'], re.I)]
    refs = [item for item in record['study_references'] if item['source'].casefold() in {'pubmed', 'doi', 'pmc'} and item['id']]
    if refs:
        lines += ['', 'Deposited publication links', *[f'{item["source"]} {item["id"]}' for item in refs]]

    geo_sample = re.search(r'\bGSM\d+\b', record['title'], re.I)
    if geo_sample:
        gsm = geo_sample.group().upper()
        lines += ['', f'GEO sample named in title: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}']
        path = geo_dir / f'{gsm}.soft.gz'
        if path.exists():
            sample = gzip.decompress(path.read_bytes()).decode()
            lines += [line for line in sample.splitlines() if GEO_LINE.match(line)]
            entries = re.findall(r'^!Sample_series_id\s*=\s*(GSE\d+)', sample, re.M)
            for series_id in dict.fromkeys(entries):
                lines += ['', f'GEO series: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={series_id}']
                series = geo_dir / f'{series_id}.soft.gz'
                if series.exists():
                    lines += [line for line in gzip.decompress(series.read_bytes()).decode().splitlines() if GEO_LINE.match(line)]
    return '\n'.join(lines) + '\n'


def packet(reviewer, manifest, evidence):
    output = io.BytesIO()
    case_order = sorted(manifest, key=lambda row: hashlib.sha256(f'{reviewer}|{row["case_id"]}'.encode()).hexdigest())
    sheet = io.StringIO(newline='')
    writer = csv.DictWriter(sheet, fieldnames=REVIEW_FIELDS, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    for row in case_order:
        case_id = row['case_id']
        writer.writerow({key: value for key, value in dict(row, evidence_file=f'evidence/{case_id}.txt').items()
                         if key in REVIEW_FIELDS and key in {'case_id', 'accession', 'bioproject', 'sra_study', 'evidence_file'}})
    with zipfile.ZipFile(output, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=7) as archive:
        archive.writestr('REVIEWER_INSTRUCTIONS.md', INSTRUCTIONS)
        archive.writestr('review_worksheet.tsv', sheet.getvalue())
        for case_id, content in sorted(evidence.items()):
            archive.writestr(f'evidence/{case_id}.txt', content)
    return output.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    root = args.root
    manifest = read_tsv(root / 'manifest.tsv')
    records = read_jsonl(root / 'sources' / 'review_evidence.jsonl.gz')
    for field in ('case_id', 'accession', 'bioproject', 'sra_study'):
        if len({r[field] for r in manifest}) != len(manifest):
            raise ValueError(f'Manifest is not unique by {field}')
    evidence = {r['case_id']: evidence_text(r, root / 'sources' / 'geo_soft') for r in records}
    if len(records) != len(manifest) or set(evidence) != {r['case_id'] for r in manifest}:
        raise ValueError('Manifest and evidence set differ')
    bundles = root / 'reviewers'
    orders, hashes = [], {}
    for reviewer in ('reviewer_1', 'reviewer_2'):
        content = packet(reviewer, manifest, evidence)
        with zipfile.ZipFile(io.BytesIO(content)) as archive:
            if archive.testzip() is not None or len(archive.namelist()) != len(manifest) + 2:
                raise ValueError(f'{reviewer} ZIP integrity failure')
            worksheet = list(csv.DictReader(io.StringIO(archive.read('review_worksheet.tsv').decode()), delimiter='\t'))
            if any(set(row.keys()) != set(REVIEW_FIELDS) or any(row[field] for field in REVIEW_FIELDS[5:])
                   or row['evidence_file'] not in archive.namelist() for row in worksheet):
                raise ValueError(f'{reviewer} worksheets are not blank or evidence files are missing')
            orders.append([row['case_id'] for row in worksheet])
        path = bundles / f'{reviewer}.zip'
        atomic(path, content)
        hashes[path.name] = hashlib.sha256(content).hexdigest()
    if orders[0] == orders[1] or set(orders[0]) != set(orders[1]):
        raise ValueError('Reviewer visit order or case matching failed')
    tsv(root / 'adjudication_template.tsv', ADMIN_FIELDS,
        ({'case_id': row['case_id'], 'accession': row['accession'], 'endpoint': endpoint,
          'adjudication_status': 'pending'} for row in manifest for endpoint in ENDPOINTS))
    jsonfile(root / 'audit' / 'review_packets.json', {'cases_per_packet': len(manifest), 'reviewers': len(orders),
             'adjudication_rows': len(manifest) * len(ENDPOINTS), 'zip_sha256': hashes})
    print(f'Two validated blinded packets, {len(manifest)} cases and {len(ENDPOINTS)} endpoints each', flush=True)


if __name__ == '__main__':
    main()
