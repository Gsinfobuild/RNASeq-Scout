## Fix inspection crash and retrieval edge cases
Date: 2026-12-07

- Fix a misspelled experiment-summary variable that caused otherwise successful dataset inspections to fail while building sample-design evidence.
- Keep optional BioSample enrichment compatible with run-level records that have no parent-study object, and reuse retrieved study records without an unnecessary copy.
- Omit optional progress callbacks when none were supplied so linked-record lookups work with normal discovery clients.
- Report an unavailable linked run count as unknown instead of zero.

Validation: 358 offline tests passed and 1 was skipped with UTF-8 mode enabled. Live NCBI tests were not run because this environment has no network access or `NCBI_EMAIL`. `git diff --check` passed.

---

## Fix PDF export failures on large or irregular records
Date: 2026-12-07

- Build large sample tables as paginated long tables and cap row text before escaping it, preventing truncation from leaving malformed HTML entities.
- Remove XML-forbidden control characters from report text so repository strings cannot break the PDF paragraph parser.
- Log the full export exception and show its type and message in the interface instead of hiding it behind a generic error.

Validation: a focused PDF-generation smoke check created a valid PDF for 500 sample rows with ampersands and control characters. Automated tests and live NCBI checks were not run. `git diff --check` passed.

---

## Improve inspection report organization and record extraction
Date: 2026-12-07

- Start PDF exports with a concise compatibility, suitability, readiness and retrieval summary; add page labels and remove the forced page break that left sparse pages.
- Label GEO Series, GEO Sample, SRA Study, SRA Experiment and SRA Run accessions by record type instead of treating a GSE accession as a run.
- Add sample-to-BioSample-to-SRA tables with reported attributes kept at sample scope, study descriptions marked as study-level evidence, and retrieval warnings shown in the report.
- Preserve per-run spot/base counts from SRA records, including runs linked from GEO samples, and report the number of runs for which counts were available.
- Represent an unavailable run public/static-data flag as unknown rather than a default `false` value.
- Replace raw validation and normalization JSON in the PDF with readable findings and field-by-field normalization tables. Make validation rules accession-aware so GEO records are not penalized for SRA-only identifiers or run totals.
- Clarify the rule-check score in the interface and retain the complete structured result in the JSON export.

Validation: automated tests and live NCBI checks were not run for this change. `git diff --check` passed.

---

## Resolve linked single-cell GEO assay context
Date: 2026-12-07

- Resolve GSM accessions embedded in SRA experiment titles and retrieve the linked GEO sample plus parent GSE title and description.
- Verify the GEO sample's deposited SRA relation against the inspected experiment or run before using cross-repository evidence for assay classification.
- Classify verified single-cell GEX evidence as a specialized single-cell RNA-seq workflow, even when the broad SRA strategy is `RNA_SEQ`.
- Leave GSM/GEX titles with unavailable or unverified GEO context uncertain rather than silently marking them conventional bulk-compatible.
- Preserve linked GEO fields in the metadata and source-linked evidence ledger; keep retrieval failures visible as warnings.

Validation: automated tests and live NCBI checks were not run for this change. Static syntax compilation and `git diff --check` are recorded at release time.

---

## Evidence review, workflow handoff, and validation support
Date: 2026-12-07

- Add a source-linked evidence ledger that separates deposited metadata from Scout interpretations.
- Add a MINSEQE-inspired checklist for metadata fields without a formal compliance verdict or aggregate score.
- Add editable reviewer labels and evidence notes that export separately and do not alter Scout predictions.
- Add optional cached ENA FASTQ file preflight with repository-reported file URLs, checksums, sizes, and an editable draft nf-core/rnaseq sample sheet.
- Add study retrieval cap controls up to 500, 50-row linked-record pagination, and progress callbacks for SRA summary batches, GEO sample retrieval, and BioSample retrieval.
- Add a blank held-out validation protocol and scorer with exact agreement, Wilson 95% confidence intervals, and endpoint confusion matrices. No reference labels or scores were added.

Validation: automated tests and live repository checks were not run for this change. Static review and `git diff --check` are recorded at release time.

---

## Study options and linked-record limits
Date: 2026-12-06

- Enable study-wide BioSample retrieval for individual SRA runs and experiments by resolving the parent study; limit that optional enrichment to 500 experiments.
- Increase optional linked-record display from 100 to 500 experiments and show a GEO-specific warning when sample retrieval is capped.
- Reuse the SRA links and run metadata already resolved from GEO sample records rather than fetching every linked experiment again.

Validation: tests were not rerun for this UI and retrieval-limit follow-up.

---

## Metadata completeness and assay evidence
Date: 2026-12-06

- Keep a GEO accession's organism unchanged when sample retrieval is partial or capped; propagate study organisms only after complete sample retrieval.
- Batch linked SRA experiment lookups for GEO studies and retain per-accession fallback when a batch search misses a record.
- Retrieve the total SRA study result count and display when the 1,000 experiment retrieval cap leaves a study summary incomplete.
- Enrich run and experiment inspections with the linked BioSample so the selected record can show its own deposited sample attributes.
- Make whole-study BioSample retrieval an explicit option so larger studies do not pay the sample-level request cost by default.
- Remove claims that paired-end layout guarantees better mapping or quantification. Report the limitations of interpreting run spot counts without assay-specific depth thresholds.
- Compare instrument claims only when the publication's Methods passage also supports the deposited assay family.

Validation: 370 tests passed and 1 was skipped with Python 3.12 (UTF-8 mode). The legacy scripts `tests/test_ncbi_summary.py` and `tests/test_ncbi_connection.py` were excluded because they issue requests at module import. Live NCBI checks succeeded for two SRA accessions, the batched `fetch_many()` path returned exact records for two experiment accessions, and `fetch_study()` retrieved 10 of 18 records while reporting the full study count. No benchmark reference labels or accuracy claims were edited.

---

## GEO/SRA retrieval and publication evidence
Date: 2026-12-05

- Retrieve complete GEO records, preserve sample protocols and attributes, follow linked SRA experiments, and report partial retrieval failures.
- Select the requested SRA run, distinguish repository sample IDs from BioSample IDs, and label spot counts correctly.
- Recognize single-cell/nucleus and mixed-assay evidence; use modality-appropriate compatibility, readiness and workflow descriptions.
- Search publications through known experiment, study and BioProject accessions, with PMC full-text search when PubMed accession searches return no records.
- Keep accession-verified study Methods evidence separate from sample assignments. Flag differing instrument claims without overwriting repository metadata.
- Explain that a metagenomic record's organism may describe its host or sample context. Do not infer a specific marker from AMPLICON alone.
- Preserve PubMed records when PMC retrieval fails and avoid guessing PMID-to-PMC links from response order.
- Include publication provenance and discrepancies in JSON, the interface and PDF exports. PDF generation no longer renders duplicate interface sections.
- Display the metadata update date in the interface.

Validation: 288 selected regression tests passed, including PDF text verification. A live SRR17732121 inspection retrieved PMC8992542 through PRJNA799167, preserved the repository MiniSeq value, flagged study-level MiSeq evidence, and retained the non-bulk-RNA-seq classification. Earlier live checks covered GSE282820 and ERX15114252. These are software regression and retrieval checks, not an independent accuracy benchmark. Benchmark reference labels and reported scores were not changed.

Limits: publication lookup is bounded to five candidate records; full text must be accessible and mention a related accession. Methods extraction is deliberately narrow. A study-level publication does not establish the group or biological independence of an individual run.

---

## Experimental-Design Confidence and Evidence Separation
Date: 2026-10-20

### Implementation
- Added a human-readable explanation for experimental-design confidence.
- Kept BioSample-level treatment and time-point observations separate
  from study-level experimental-design assignments.
- Updated the Streamlit interface to display the confidence rationale
  and available BioSample-level observations separately.
- Added regression tests for confidence explanations and evidence separation.

### Validation
- Full test suite: 178 passed.
- Python syntax checks passed.
- Git whitespace check passed.
- Commit: `8a2caaa` — Explain experimental design confidence and evidence.

### Remaining Work
- Validate confidence assignments against representative real RNA-seq studies.
- Evaluate incomplete and conflicting metadata and avoid unsupported design claims.
- Assess confidence calibration against independently curated evidence.

---

# RNASeq Navigator Development Log

## Version 0.4.0
Date: 2026-08-02

### Major Milestone
Implemented a complete metadata discovery framework capable of discovering, parsing, ranking, and selecting representative RNA-seq datasets directly from NCBI.

---

## New Features

### Metadata Retrieval Engine

- Implemented Entrez-based metadata retrieval
- Automatic accession resolution
- Automatic ESummary retrieval
- Retrieval of ExpXml and Runs metadata

---

### Metadata Parser

Implemented a production-ready SRA parser capable of extracting:

- BioProject
- Study
- Experiment
- Run
- BioSample
- Organism
- Library Strategy
- Library Source
- Library Selection
- Library Layout
- Platform
- Instrument Model
- Sequencing Statistics
    - Total Spots
    - Total Bases

Metadata are now stored in structured dataclass objects instead of dictionaries.

---

### Metadata Models

Introduced strongly typed metadata classes:

- Metadata
- ProjectMetadata
- StudyMetadata
- ExperimentMetadata
- RunMetadata
- SampleMetadata

---

### Regression Testing Framework

Implemented automated regression testing for metadata parsing.

Capabilities:

- Batch testing
- Metadata validation
- Category-wise reporting
- Parser accuracy calculation

---

### Dataset Verification

Implemented automatic verification of benchmark datasets.

Checks include:

- Organism consistency
- Library strategy
- Layout
- Category assignment
- Benchmark integrity

This revealed incorrectly categorized benchmark datasets, demonstrating successful metadata validation.

---

### Dataset Discovery Engine

Implemented automatic RNA-seq dataset discovery using biological search criteria.

Supported filters:

- Organism
- Library Strategy
- Library Layout
- Maximum Results

The discovery engine now returns fully parsed Metadata objects rather than accession IDs.

---

### Dataset Diversity Engine

Implemented representative dataset selection.

Supported strategies:

- Unique BioProject
- Unique Study
- Unique Run

This removes redundant technical replicates from benchmark datasets.

---

### Dataset Ranking Engine

Implemented quality-based ranking of candidate datasets.

Current scoring incorporates:

- Sequencing depth
- Metadata completeness
- Library strategy
- Platform information
- Instrument information
- Public availability

Representative datasets are now selected based on metadata quality rather than first occurrence.

---

## Testing

Successfully validated:

- Metadata parsing
- Dataset discovery
- Dataset ranking
- Representative dataset selection

Example:

Query:

Organism:
Mycobacterium tuberculosis

Strategy:
RNA-Seq

Layout:
PAIRED

Results:

- 20 candidate datasets
- 19 metadata records parsed
- 4 representative BioProjects selected automatically

---

## Architecture

Current workflow:

User Query
    ↓
Dataset Discovery
    ↓
NCBI Entrez Search
    ↓
Metadata Retrieval
    ↓
Metadata Parser
    ↓
Metadata Objects
    ↓
Dataset Ranking
    ↓
Representative Selection

---

## Current Development Status

Completed:

- Metadata retrieval
- Metadata parsing
- Metadata models
- Regression testing
- Dataset discovery
- Dataset verification
- Diversity filtering
- Dataset ranking

Remaining:

- Metadata normalization
- Metadata validation
- Metadata cache integration
- CLI enhancements
- Dataset recommendation engine

Overall completion of metadata subsystem:

≈98%
