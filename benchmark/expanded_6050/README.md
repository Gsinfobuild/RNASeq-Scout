# Fivefold RNASeq-Scout benchmark

The frozen panel contains 6,050 distinct BioProjects, one indexed experiment per project. It retains the 1,210-project panel and adds 4,840 projects, with 5,000 source-screened conventional bulk candidates and 1,050 near neighbors overall. Seven near-neighbor families are represented. Some long-read slots were reassigned to other families when distinct eligible projects ran short. Screening strata describe case selection.

The original Scout revision is `df951cfbf08a0fb51a8072ffd7379088e9626b69`. The final benchmark fix is `7118a97` on the isolated `codex/benchmark-6050-verified` branch. `scout-benchmark-fixes.patch` contains all three implementation commits. Each replay calls the canonical `RNASeqNavigator.inspect()` against identical archived SRA summaries and linked GEO records. All 6,050 SRA summaries and 4,406 of 4,410 requested GEO samples were available. The replay used available evidence for those four cases. Live publication lookup and optional BioSample enrichment were outside the frozen replay. The structured comparator reads the submitted strategy, source and selection from the same SRA summaries.

The 4,840 additions were assigned by a fixed BioProject hash to development (1,202) and reserved (3,638) cohorts before replay. Three disjoint stratified source checks each had labels locked before predictions were opened for their cases. The first 32-case check and a second 16-case check subsequently informed code fixes. The last 16-case sample was kept apart from development and one of its cases was unresolved. All three checks were performed by one analyst and the results describe the sampled strata. A separate regression check uses the 48 assessable cases from the previous preliminary 49-case disagreement audit.

The two reviewer ZIPs each contain an independently ordered worksheet and deposited evidence for all 6,050 cases. Use the separate adjudication template to record decisions after reviews are returned. The panel-wide run counts and differences describe Scout's decisions. Independent panel-wide accuracy and suitability agreement remain pending.

## Results

Both the original and corrected Scout completed all 6,050 inspections. The three-field baseline returned a decision for every experiment, including an uncertain label when its rules could not establish compatibility. The corrected Scout changed 382 compatibility calls and 451 suitability calls relative to the original.

| Endpoint in the last source check | Structured baseline | Original Scout | Corrected Scout |
| --- | ---: | ---: | ---: |
| Modality group | 8/15 | 9/15 | 12/15 |
| Bulk compatibility | 9/15 | 10/15 | 13/15 |

Corrected Scout agreed with the reviewed compatibility labels for two long-read and two single-cell libraries that the structured baseline missed. It still left one supported ribosome-profiling library uncertain and treated one targeted AmpliSeq library as bulk-compatible. A targeted V(D)J assay was correctly excluded from conventional bulk RNA-seq but grouped with cell-resolved assays. These judgments are in `verification_source_comparison.tsv`. The older preliminary disagreement audit remains a development check.

## Reproduce from the repository root

This checkout includes the run summaries, manifest and benchmark code. The frozen repository payloads, score-join tables and reviewer files are stored in the local evaluation archive.

With the project virtual environment active, provide a clean checkout at the original revision and checkouts at the three fix revisions listed in the run manifests. Each checkout should be clean. Set `NCBI_EMAIL` for Scout's NCBI client. Extract `frozen-sources.tar.gz` into the suite directory to use the archived evidence.

```bash
prior=benchmark/heldout_20261211
suite=benchmark/expanded_6050
python "$suite/replay.py" "$prior" "$suite" --scout "$SCOUT_ORIGINAL" --run prepare
python "$suite/replay.py" "$prior" "$suite" --scout "$SCOUT_ORIGINAL" --run original
python "$suite/replay.py" "$prior" "$suite" --scout "$SCOUT_FIXED" --run fixed
python "$suite/replay.py" "$prior" "$suite" --scout "$SCOUT_REFINED" --run refined
python "$suite/replay.py" "$prior" "$suite" --scout "$SCOUT_VERIFIED" --run verified
python "$suite/summarize.py" "$prior" "$suite"
```

Create a separate analysis copy to rerun a completed prediction set. Retain each source-review TSV, its lock and the matching sample manifest together. `expanded_benchmark_summary.json` contains paired comparisons, run metadata and reference counts. `changed_decisions.tsv` lists changes from the original Scout to the final fix.
