# Reading an accession report

Use **Inspect** to decide whether a public dataset could answer your question. After clicking **Assess dataset**, start with **Overview**. **Save report · PDF** and **Save full record · JSON** export the same inspection.

## Three separate decisions

| Decision | What to check |
| --- | --- |
| Bulk compatibility | Does the deposited library measure conventional bulk gene expression? Look at the assay, read layout, instrument and supporting evidence. A broad RNA-Seq label can also describe a specialized assay. |
| Suitability | Are the sample labels, conditions, experimental units and controls sufficient for the question? |
| Readiness | What still needs review before using the files? Check read access, annotation, units, sample identity, pairing and independent replication. |

The overview counts distinct sample identifiers, experiments and runs in the selected scope. BioSample IDs take priority over repository sample IDs. A sample label may be a Scout interpretation. It does not establish that measurements are independent. The sample map and evidence ledger show the basis for each interpretation. When the record is ambiguous or combines assays, inspect each relevant library before choosing a workflow.

### Reading control and exposure labels

For a complete bulk series, Scout can report two groups when the same deposited exposure or treatment field identifies one control label and one treatment label across all samples. It checks the labels against the sample-level interpretation and counts repeated libraries for the same identifier once. Ambiguous labels, conflicting assignments, partial coverage and additional treatment levels prevent this two-group summary. The original rows remain available for inspection.

These labels can identify a candidate comparison. They cannot establish biological independence, pooling, matching, a collection time or a final statistical model. Review the sample-to-run map and methods before interpreting group differences. The report distinguishes the presence of run identifiers from verified file access.

## What Scout follows

| Input | Scope |
| --- | --- |
| SRR, ERR, DRR | Only the requested run contributes to totals. Other runs in its experiment stay separate. |
| SRX, ERX, DRX | All returned runs of that experiment, its BioSample and available library methods. A GEO sample named in the title must link back to the library before it can supply assay evidence. |
| SRP, ERP, DRP | The SRA experiment records belonging to that study. Scout checks for mixed assays before providing a study-wide conclusion. |
| SRS, ERS, DRS, SAMN, SAMEA, SAMD, PRJNA, PRJEB, PRJDB | Matching SRA experiment records. The source must have indexed sequencing experiments. |
| GSM | The submitted sample, its named parent series where available and the experiment links deposited for that sample. |
| GSE | The deposited series, listed samples up to the chosen limit and the corresponding SRA experiment links. For a platform (GPL) or curated dataset (GDS), use a related GSE or GSM. |

The UI and command line request publication context, direct annotations, available file listings and study BioSample annotations by default. A run or experiment only expands to other study BioSamples when asked. A source may be missing, unavailable or inconsistent. The report marks partial coverage and lists lookup failures. Unknown counts are left unresolved. When any selected run lacks a base or spot count, its respective total remains unknown.

The default GEO sample and BioSample annotation limits are 100 each. The application offers 100, 250 and 500. The CLI accepts `--limit 1` through `--limit 500` for both. The underlying SRA study query retrieves up to 1,000 experiment summaries. The optional linked experiment view is capped separately and can only display retrieved records. A GEO sample can link to several libraries. For series, the coverage denominator counts deposited GEO sample identifiers.

## Files and evidence

The PDF includes a decision summary, study and library details, an analysis plan, warnings, sample and run mappings, file evidence and source references. Long studies use compact sample rows. Repeated methods are consolidated. Use the PDF reader's **Attachments** panel for the complete UTF-8 inspection record, or download JSON separately if the viewer hides attachments. The two copies contain identical bytes. Edited review worksheets and edited sample sheets are separate downloads.

The JSON contains retrieved source fields, available raw SRA summaries, GEO fields with repeated values, sample annotations, applicable publication evidence, decisions, validation and lookup warnings. The schema is `rnaseq-scout/inspection-1`. Where validation and normalization reuse the main metadata, the JSON pointer `#/metadata` identifies that object. This is a snapshot of what Scout retrieved. It cannot recover unreported details or include all underlying publications, remote files or sequencing reads.

**Data & plan** shows GEO supplementary links and available ENA FASTQ metadata. If ENA misses a run or fails, Scout attempts to retain SRA file metadata, including archive locations when supplied. These archive entries never populate FASTQ columns. A listed URL or checksum does not verify download access, file integrity or read quality. Confirm units and sample mapping before using processed files. Use any exported sample sheet as a draft.

## Command line

With the project dependencies installed and `NCBI_EMAIL` set, run the following from the repository root.

```bash
python -m rnaseq_nav inspect GSE102060 --limit 100 --pdf reports/GSE102060.pdf --save-json reports/GSE102060.json
python -m rnaseq_nav inspect SRX7651778 --pdf reports/SRX7651778.pdf
python -m rnaseq_nav inspect GSM2722578 --no-publications --no-files --json
```

Use `--no-files` to skip dedicated file checks, `--no-publications` to skip publication lookup and `--no-study-biosamples` to skip study annotation requests. The direct experiment package may itself include archive metadata. Use `--study-biosamples` to include parent-study annotation context for an SRA run or experiment. In Python, `RNASeqNavigator.inspect()` retains its lightweight defaults. Pass `detailed=True` for direct enrichment and `enrich_study_biosamples=True` for optional study annotation retrieval.

## Verification

Run `python -m pytest tests/test_accession_reports.py` for repository-independent checks. Install `pypdf` to exercise the PDF attachment assertions. The UI checks use Streamlit's AppTest. The complete suite includes live repository checks and requires network access and `NCBI_EMAIL`. Passing software tests does not establish biological accuracy or independent reviewer agreement.
