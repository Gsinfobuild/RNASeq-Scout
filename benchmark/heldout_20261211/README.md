# RNASeq-Scout held-out metadata benchmark

This benchmark indexes one experiment per BioProject and per SRA study. The target is 1,000 candidate conventional bulk RNA-seq studies plus up to 30 studies per near-neighbor assay stratum. The bulk candidates meet a source-evidence screen and await independent labels. The panel is enriched for ambiguous assay boundaries, so aggregate accuracy would describe this panel's composition. It would not estimate the frequency of errors across SRA.

## Public benchmark package

This checkout includes the manifest, acquisition and scoring code, run summaries, and the aggregate preliminary audit. The workflow below uses the local archived evidence, per-case predictions and reviewer files when available. Start with the acquisition commands to rebuild source material, and verify all manifests against the archived digests.

## Files

| File | Contents |
| --- | --- |
| `manifest.tsv` | Administrator panel, project identifiers, sampling strata and source fields |
| `audit/panel_freeze.json` | Frozen manifest digest, allocation, source verification and exclusion counts |
| `sources/sra_summary.jsonl.gz` | Original SRA ESummary fields supplied to both methods |
| `sources/sra_packages.xml.gz` | Full public SRA experiment packages for source review |
| `sources/geo_soft/` | Linked GEO records recovered from accessions present in SRA titles |
| `predictions/scout.tsv` | Scout predictions for modality group, bulk compatibility and suitability |
| `predictions/structured_baseline.tsv` | Structured-field predictions for modality group and bulk compatibility |
| `predictions/*_details.tsv` | Raw Scout classifications and evidence, or structured fields and baseline rule |
| `predictions/paired_disagreement.tsv` | Paired output agreement by sampling stratum before review |
| `reviewers/reviewer_1.zip`, `reviewers/reviewer_2.zip` | Share one packet per reviewer. Each contains source evidence, the rubric and an independently ordered blank worksheet |
| `adjudication_template.tsv` | Administrator-only template for adjudicated references |

Descriptions and protocols contain repository text. Machine-readable TSVs should be imported as text when opening them in spreadsheet software.

## Selection and project separation

Discovery used public ENA metadata and supplemental NCBI SRA title searches. The sampled organisms are *Arabidopsis thaliana*, rice, maize, budding yeast, fruit fly, *C. elegans*, zebrafish, human and mouse. The primary search window was 2024–2026, with older records eligible for supplemental near-neighbor queries. Discovery dates and query limits are in the audit JSON files. Archive query caps and incomplete results make this a seeded challenge panel drawn from the retrieved candidate pools.

Bulk candidates have short-read Illumina RNA-seq, transcriptomic library source, a whole-transcriptome protocol or explicit bulk assay evidence, and no competing specialized assay signal in the screening metadata. Near-neighbor searches cover single-cell, single-nucleus, small RNA, targeted RNA, ribosome profiling, RNA enrichment or binding assays, and long-read or direct RNA. Within a stratum, candidate ranking prioritizes explicit bulk evidence or, for near-neighbors, misleading generic RNA-seq fields. The stable SHA-256 rank interleaves available organism groups to reduce domination by the largest archives. Exact experiment, project and study identifiers were verified using SRA EFetch, and one experiment per project and study was selected before running the models. Rejections are in the audit log.

The known-development exclusion inventory covers the local checkout's benchmark, evaluation and case-study files and the pinned public checkout, including accession-bearing documents and snapshot archives. Exclusions use known accession, project, study and sample identifiers and parent projects recovered by an NCBI crosswalk. Normalized duplicate study titles are also excluded. Some historical accessions did not resolve to a parent project. The audit preserves their identifiers and reports the resolution gap. Reviewers should record prior exposure separately. Related work across different project accessions may only be apparent during curation.

## Frozen replay

The Scout run uses the clean public commit recorded in `predictions/run_summary.json`. It calls `RNASeqNavigator.inspect()` with the public SRA summaries and any archived linked GEO records supplied through its normal client interfaces. It does not enrich individual BioSamples, sweep the entire study, or query PubMed during replay. PubMed enrichment is outside the three frozen endpoints. The full SRA EFetch packages are reviewer evidence. The primary Scout run uses native ESummary fields and therefore does not receive protocols from EFetch when ESummary omitted them.

The baseline independently reads `LIBRARY_STRATEGY`, `LIBRARY_SOURCE` and `LIBRARY_SELECTION` from the same SRA ESummary. It recognizes explicit cell-resolved and specialized fields, calls conventional bulk when `RNA-Seq` and `TRANSCRIPTOMIC` agree in the absence of a modeled specialized selection, and preserves missing or ambiguous cases. It supplies no suitability prediction. Both methods retain failures in the prediction files. Raw Scout modality, workflow and rationale are available for finer error review.

Run from the repository root with Scout's Python environment. Set `NCBI_EMAIL` for public archive acquisition. Keep the supplied source snapshot and manifest when replaying the completed benchmark.

```bash
suite=benchmark/heldout_20261211
python "$suite/collect.py" "$suite" --expanded --prior "$PWD" --prior "$SCOUT_CLEAN_CHECKOUT"
python "$suite/fetch.py" "$suite" --prior-only
python "$suite/neighbor_search.py" "$suite"
python "$suite/fetch.py" "$suite"
python "$suite/resolve_prior.py" "$suite"
python "$suite/run.py" "$suite" --scout "$SCOUT_CLEAN_CHECKOUT"
python "$suite/review.py" "$suite"
python "$suite/verify.py" "$suite"
```

Use a separate output copy to rerun an already frozen prediction set.

## Independent adjudication and scoring

Collect both independently completed worksheets. Prepare the reference table before sharing the model outputs with the adjudicator. The preparation step accepts concordant reviewer decisions and flags the rest as pending. It does not read Scout or baseline predictions.

```bash
python "$suite/adjudicate.py" "$suite" --reviewer-1 returned_r1.tsv --reviewer-2 returned_r2.tsv --output blind_review
```

Save a copy of `reference_for_adjudication.tsv`. For each pending row, enter the reference label, the adjudicator identifier, and an evidence note, then set `adjudication_status` to `adjudicated`. Keep both original reviewers’ entries. After adjudication, run the paired comparison.

```bash
python "$suite/adjudicate.py" "$suite" --reviewer-1 returned_r1.tsv --reviewer-2 returned_r2.tsv \
  --adjudicated finalized_reference.tsv --output adjudicated_results
```

The score report distinguishes cases where only Scout agrees with reference, only the baseline agrees, both agree, or neither agrees. It reports those counts by endpoint and discovery stratum and records the reviewer evidence for each frozen method disagreement. The primary comparison excludes reported prior exposure and uncertain exposure. It reports unresolved reference decisions separately. The suitability denominator is the count of reference-compatible cases with an assessable suitability label. `insufficient_information` is an assessable conclusion about the metadata. An `uncertain` reference is counted separately, and a Scout failure remains in the denominator if the reference is assessable.
