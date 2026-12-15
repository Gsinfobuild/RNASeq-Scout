# RNASeq Scout benchmark scorecard

Scores are shown as matches over the scored denominator, except where the table calls them completion, coverage or output counts. The panels use different references and overlap in some places. The 6,050-project replay includes the original 1,210 projects. Independent human adjudication remains pending.

## Project-disjoint expansion and evidence recovery

The [expanded evaluation](expanded_evaluation/README.md) screens 15,873 BioProjects across two cohorts. This includes the historical 6,050, of which 4,097 had provisional compatibility labels. The other 9,823 projects were selected without classifier predictions. Five had conflicting or missing IDs and 6,422 more lacked a clear label. All scores below use provisional references.

| Question | Scout | Comparator |
| --- | ---: | ---: |
| Compatibility across assessable additional projects | 3,254/3,396 | 2,783/3,396 structured |
| Incompatible near neighbors among additional projects | 1,687/1,811 | 1,236/1,811 structured |
| Additional provisional bulk controls | 1,567/1,585 | 1,547/1,585 structured |
| Positive suitability recall on new SRA-only data | 11/25 | 1/25 before fix |
| Positive suitability recall on archive with GEO available | 160/326 | 142/326 before fix |
| All available design labels after masking BioSample attributes in the archive | 1,736/1,794 with GEO | 69/1,794 without GEO |

The compatibility classifier remained unchanged. Suitability and recovery are development comparisons. The archive, paired subsets and historical panels overlap. Do not sum their denominators.

## Expanded near-neighbor development benchmark

The [500-project comparison](near_neighbor_500/README.md) preserves the 112 assessable cases below and adds 388 projects from the archived collection. The revised Scout agreed with 453/500 (90.6%) provisional bulk-compatibility labels, compared with 369/500 for Scout at `858bc05` and 205/500 for the structured-field rule. The revised tool matched 444/491 incompatible labels and 9/9 compatible labels. All three methods matched 100/100 separate bulk controls.

The same provisional labels were used for all methods. The panel informed classifier development. Independent review remains pending. The 19 uncertain calls count among the 47 disagreements. These numbers address workflow compatibility only.

## 1. Historical provisional verification

The final revision is `562b8ff`. The prior corrected revision is `7118a97` and the original revision is `df951cf`. The latest source rubric was locked before predictions were examined for these projects. For assay endpoints, 212 of 268 in-scope cases were assessable, including 112 of 168 near-neighbor candidates. The 333-case blinded packet also includes 65 reserve bulk candidates.

| Endpoint | Structured baseline | Original Scout | Prior corrected Scout | Final Scout |
| --- | ---: | ---: | ---: | ---: |
| Broad modality | 136/212 (64.2%) | 137/212 (64.6%) | 176/212 (83.0%) | **177/212 (83.5%)** |
| Bulk compatibility | 139/212 (65.6%) | 139/212 (65.6%) | 178/212 (84.0%) | **179/212 (84.4%)** |
| Bulk compatibility among the 100 suitability-panel bulk cases | 100/100 | 99/100 | 100/100 | **100/100** |
| Bulk compatibility among all reference-compatible cases | 102/102 | 101/102 | 102/102 | **102/102** |
| Exclusion among reference-incompatible cases | 37/110 (33.6%) | 38/110 (34.5%) | 76/110 (69.1%) | **77/110 (70.0%)** |
| Bulk compatibility on near neighbors | 39/112 (34.8%) | 40/112 (35.7%) | 78/112 (69.6%) | **79/112 (70.5%)** |
| Broad modality on near neighbors | 36/112 (32.1%) | 38/112 (33.9%) | 76/112 (67.9%) | **77/112 (68.8%)** |
| Suitability on compatible cases | — | 88/100 | 90/100 | **94/100** |
| Potentially suitable | — | 88/91 (96.7%) | 90/91 (98.9%) | **91/91** |
| Suitable | — | 0/9 | 0/9 | **3/9 (33.3%)** |

The final Scout rated the other six reference-suitable cases as potentially suitable. Among 110 reference-incompatible cases, it called 77 incompatible, 31 compatible and two uncertain. The structured baseline covers modality and compatibility.

| Candidate stratum | Assessable / in scope | Compatibility baseline | Compatibility original | Compatibility prior | Compatibility final | Broad modality baseline | Broad modality original | Broad modality prior | Broad modality final |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Bulk RNA-seq | 100/100 | 100/100 | 99/100 | 100/100 | 100/100 | 100/100 | 99/100 | 100/100 | 100/100 |
| Long-read RNA | 16/24 | 1/16 | 1/16 | 16/16 | 16/16 | 1/16 | 1/16 | 16/16 | 16/16 |
| Ribosome profiling | 19/24 | 1/19 | 1/19 | 8/19 | 8/19 | 1/19 | 1/19 | 8/19 | 8/19 |
| RNA enrichment or immunoprecipitation | 19/24 | 16/19 | 1/19 | 15/19 | 15/19 | 16/19 | 1/19 | 15/19 | 15/19 |
| Single-cell RNA | 14/24 | 0/14 | 10/14 | 9/14 | 9/14 | 0/14 | 10/14 | 9/14 | 9/14 |
| Single-nucleus RNA | 16/24 | 8/16 | 14/16 | 14/16 | 14/16 | 7/16 | 14/16 | 14/16 | 14/16 |
| Small RNA | 19/24 | 9/19 | 9/19 | 12/19 | 12/19 | 9/19 | 9/19 | 12/19 | 12/19 |
| Targeted RNA | 9/24 | 4/9 | 4/9 | 4/9 | 5/9 | 2/9 | 2/9 | 2/9 | 3/9 |
| **Total** | **212/268** | **139/212** | **139/212** | **178/212** | **179/212** | **136/212** | **137/212** | **176/212** | **177/212** |

The candidate strata reflect how cases were selected. Two near-neighbor cases had source-supported bulk compatibility, one in ribosome profiling and one in RNA enrichment.

| Broad reference class | Structured baseline | Original Scout | Prior corrected Scout | Final Scout |
| --- | ---: | ---: | ---: | ---: |
| Bulk RNA | 102/102 | 101/102 | 102/102 | 102/102 |
| Cell-resolved RNA | 7/30 | 24/30 | 23/30 | 23/30 |
| Small or noncoding RNA | 9/19 | 9/19 | 12/19 | 12/19 |
| Other specialized RNA | 18/61 | 3/61 | 39/61 | 40/61 |

| Paired result against the structured baseline | Both agreed | Only final Scout agreed | Only baseline agreed | Neither agreed |
| --- | ---: | ---: | ---: | ---: |
| Broad modality, 212 cases | 135 | 42 | 1 | 34 |
| Bulk compatibility, 212 cases | 137 | 42 | 2 | 31 |

Sources [verification results](reviewer_verification/benchmark_results.json).

## 2. Earlier 100-case suitability development panel

This disjoint source-rubric comparison informed the last code changes. The revision scored here is `f047a76`. The assay denominators include 100 bulk cases and 115 assessable near-neighbor cases.

| Endpoint | Structured baseline | Original Scout | Prior corrected Scout | Development revision |
| --- | ---: | ---: | ---: | ---: |
| Broad modality | 140/215 | 138/215 | 184/215 | 184/215 (85.6%) |
| Bulk compatibility | 141/215 | 139/215 | 185/215 | 185/215 (86.0%) |
| Suitability | — | 88/100 | 91/100 | 94/100 |
| Potentially suitable | — | 88/91 | 91/91 | 91/91 |
| Suitable | — | 0/9 | 0/9 | 3/9 |

| Bulk compatibility by candidate stratum | Structured baseline | Original Scout | Prior corrected Scout | Development revision |
| --- | ---: | ---: | ---: | ---: |
| Bulk RNA-seq | 100/100 | 100/100 | 100/100 | 100/100 |
| Long-read RNA | 0/14 | 0/14 | 14/14 | 14/14 |
| Ribosome profiling | 0/21 | 0/21 | 11/21 | 11/21 |
| RNA enrichment or immunoprecipitation | 16/22 | 0/22 | 16/22 | 16/22 |
| Single-cell RNA | 1/11 | 11/11 | 10/11 | 10/11 |
| Single-nucleus RNA | 6/13 | 10/13 | 13/13 | 13/13 |
| Small RNA | 11/22 | 11/22 | 14/22 | 14/22 |
| Targeted RNA | 7/12 | 7/12 | 7/12 | 7/12 |

Source [development comparison](reviewer_closure/benchmark_results.json).

## 3. Expanded 6,050-project benchmark and source checks

The selection contains 5,000 bulk candidates and 1,050 near neighbors. The near-neighbor selection includes 158 each for targeted RNA, single-cell RNA, single-nucleus RNA, ribosome profiling and RNA enrichment, 157 small-RNA projects and 103 long-read projects. Reference labels were established for the source checks below. The 6,050-project counts measure inspection coverage.

| Coverage or output measure | Result |
| --- | ---: |
| Archived SRA summaries | 6,050/6,050 |
| Archived requested GEO samples | 4,406/4,410 |
| Archived requested GEO series | 4,402/4,402 |
| Scout completion, original, initial fix, refined fix, prior corrected, and final reviewer-closure revisions | 6,050/6,050 each |
| Original replay against archived Scout decisions on the 1,210-project subset | 1,210/1,210 each for modality, compatibility and suitability |
| Final Scout compatibility outputs | 5,311 compatible, 703 incompatible, 36 uncertain |
| Final Scout suitability outputs | 5,098 potentially suitable, 213 suitable, 703 out of scope, 36 uncertain |

| Single-analyst check | Endpoint | Structured baseline | Original Scout | Initial fix | Refined fix | Prior corrected Scout |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 49 disagreements, 48 assessable, used to guide fixes | Broad modality and compatibility, each | 24/48 | 17/48 | — | — | 48/48 |
| First reserved source review, later used during fixes | Broad modality and compatibility, each | 16/32 | 16/32 | 19/32 | 29/32 | 29/32 |
| Fresh source review, later used during fixes | Broad modality and compatibility, each | 5/15 | 7/15 | 6/15 | 6/15 | 12/15 |
| Disjoint verification sample | Broad modality | 8/15 | 9/15 | 11/15 | 11/15 | 12/15 |
| Disjoint verification sample | Bulk compatibility | 9/15 | 10/15 | 12/15 | 12/15 | 13/15 |

One of 16 records was unresolved in each of the fresh and disjoint reviews. Source [expanded benchmark summary](expanded_6050/expanded_benchmark_summary.json).

## 4. Original 1,210-project panel and 49-case disagreement audit

| Measurement | Result |
| --- | ---: |
| Panel composition | 1,000 bulk candidates and 210 near neighbors |
| Original Scout and structured baseline completed | 1,210/1,210 each |
| Between-method agreement for broad modality and compatibility | 1,161/1,210 each (96.0%) |
| Disagreement cases supported only Scout | 17/49 |
| Disagreement cases supported only baseline | 24/49 |
| Disagreement cases supported neither | 7/49 |
| Disagreement audit unresolved | 1/49 |
| Scout-supported cases using linked GEO / experiment title | 8/17 and 9/17 |
| Source-supported bulk-compatible cases in the disagreement subset | 11/49 |

| Disagreement stratum | Scout supported | Baseline supported | Neither supported | Unresolved |
| --- | ---: | ---: | ---: | ---: |
| Single-cell RNA | 6 | 7 | 0 | 0 |
| Single-nucleus RNA | 11 | 1 | 0 | 0 |
| Small RNA | 0 | 0 | 1 | 0 |
| Targeted RNA | 0 | 0 | 0 | 0 |
| Ribosome profiling | 0 | 2 | 1 | 0 |
| RNA enrichment or immunoprecipitation | 0 | 14 | 3 | 1 |
| Long-read RNA | 0 | 0 | 2 | 0 |
| **Total** | **17** | **24** | **7** | **1** |

The preliminary audit covered the 49 disagreements, with model outputs visible. Sources [original replay](heldout_20261211/predictions/run_summary.json) and [disagreement audit](heldout_20261211/audit/preliminary_disagreements_summary.json).

## 5. Manuscript SRA development panel

| Endpoint | Matches | Agreement | Reported 95% interval |
| --- | ---: | ---: | ---: |
| Compatibility, strategy-only rule | 94/100 | 94.0% | 87.5–97.2% |
| Compatibility, strategy plus library source | 96/100 | 96.0% | 90.2–98.4% |
| Compatibility, Scout | 96/100 | 96.0% | 90.2–98.4% |
| Specific sequencing type | 94/100 | 94.0% | 87.5–97.2% |
| Broad sequencing category | 97/100 | 97.0% | 91.5–99.0% |
| Suitability among reference-compatible experiments | 7/9 | 77.8% | 45.3–93.7% |
| Suitability across all experiments, including incompatibility decisions | 94/100 | 94.0% | 87.5–97.2% |
| Experimental design, assigned field, semantic and strict scoring | 70/100 each | 70.0% | 60.4–78.1% |
| Direct metadata, organism, layout and strategy | 150/150 | 100.0% | — |
| Combined metadata and interpretation, five checks | 243/250 | 97.2% | 94.0–99.6% |
| RNA subset compatibility, strategy-only rule | 32/36 | 88.9% | 74.7–95.6% |
| RNA subset compatibility, strategy plus source and Scout | 34/36 each | 94.4% | 81.9–98.5% |
| RNA subset specific sequencing type | 33/36 | 91.7% | 78.2–97.1% |
| RNA subset broad sequencing category | 35/36 | 97.2% | 85.8–99.5% |
| Paired design field, default evidence | 31/50 | 62.0% | 48.2–74.1% |
| Paired design field, with sample data | 43/50 | 86.0% | 73.8–93.0% |

The 94/100 all-record suitability figure includes 87 agreements on incompatibility. Scout and strategy plus source gave identical compatibility calls in 100/100 cases. The paired exact test versus strategy alone gave P = 0.50. In the paired design comparison, 30 agreed in both conditions, 13 gained agreement, one lost agreement and six agreed in neither condition (exact P = 0.0018).

| Submitted strategy | Specific modality | Broad modality | Bulk compatibility | Assigned design field | Suitability across stratum |
| --- | ---: | ---: | ---: | ---: | ---: |
| ATAC-seq | 12/13 | 12/13 | 12/13 | 9/13 | 12/13 |
| Bisulfite-seq | 13/13 | 13/13 | 13/13 | 9/13 | 13/13 |
| ChIP-seq | 12/13 | 12/13 | 12/13 | 10/13 | 12/13 |
| Hi-C | 12/13 | 13/13 | 13/13 | 7/13 | 13/13 |
| miRNA-seq | 11/12 | 12/12 | 12/12 | 6/12 | 12/12 |
| ncRNA-seq | 11/12 | 11/12 | 11/12 | 10/12 | 11/12 |
| RNA-seq | 11/12 | 12/12 | 11/12 | 8/12 | 9/12 |
| WGS | 12/12 | 12/12 | 12/12 | 11/12 | 12/12 |

Ten development records were retained for bulk screening. Eight were predicted potentially suitable and two suitable. All ten received an exploratory readiness recommendation. This is a readiness output count. Sources revised V4 manuscript and Supplementary Data 2 files `current/scorecard.tsv`, `current/obs.tsv` and `current/default-comparisons.tsv`.

## 6. Experimental design across 50 SRA and 50 GEO records

Each cell shows earlier to revised agreement on the same panel and corrected labels. Specific-only rows exclude missing, uncertain and unestablished labels. The SRA and GEO samples differ in scope and selection.

| Design endpoint | SRA, all | GEO, all | Combined, all | SRA, specific only | GEO, specific only | Combined, specific only |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Condition | 29/50 → 40/50 | 37/50 → 46/50 | 66/100 → 86/100 | 22/40 → 33/40 | 35/47 → 44/47 | 57/87 → 77/87 |
| Control | 50/50 → 50/50 | 45/50 → 48/50 | 95/100 → 98/100 | 9/9 → 9/9 | 1/5 → 4/5 | 10/14 → 13/14 |
| Treatment | 44/50 → 45/50 | 40/50 → 45/50 | 84/100 → 90/100 | 15/17 → 16/17 | 22/26 → 23/26 | 37/43 → 39/43 |
| Sampling time | 35/50 → 36/50 | 35/50 → 46/50 | 70/100 → 82/100 | 15/27 → 16/27 | 4/18 → 15/18 | 19/45 → 31/45 |
| Replicate status | 48/50 → 48/50 | 37/50 → 46/50 | 85/100 → 94/100 | 23/24 → 23/24 | 8/18 → 17/18 | 31/42 → 40/42 |
| **Five fields pooled** | **206/250 → 219/250** | **194/250 → 231/250** | **400/500 → 450/500** | **84/117 → 97/117** | **70/114 → 103/114** | **154/231 → 200/231** |
| **All five fields match on a record** | **21/50 → 26/50** | **17/50 → 38/50** | **38/100 → 64/100** | — | — | — |

Overall field agreement increased from 80.0% to 90.0%, a gain of 10.0 percentage points (reported paired bootstrap 95% interval 7.6–12.4 points). Under the original reference, the result was 401/500 to 449/500. The enriched SRA fields shown here are the same 219/250 result in the SRA scorecard, with a reported interval of 83.2–91.6%. Sources revised V4 manuscript and Supplementary Data 2 files `mixed/before/scores.tsv`, `mixed/after/scores.tsv` and `mixed/README.md`.

## 7. Live retrieval, performance and older engineering checks

| Check | Result | Meaning |
| --- | --- | --- |
| Archived live SRA benchmark, unique studies and projects | 200/200 inspections succeeded, 200/200 accession matches | Live retrieval and accession resolution |
| Routing in the same live SRA panel | 200/200 agreed with the submitted strategy-only rule | 25/25 for each of RNA-seq, miRNA-seq, ncRNA-seq, ATAC-seq, ChIP-seq, Hi-C, WGS and bisulfite-seq |
| Frozen/live reproducibility, same panel | 200/200 matched | Replaying archived evidence |
| Latency, same live SRA panel | 2.47 s median, 3.48 s 95th percentile | Historical serial requests, including network time |
| Legacy GEO routing and scalability panel | 7/14 passed, 7/14 timed out | Positive cases 7/9 passed, negative controls 0/4 completed, stress case 0/1 completed within 120 seconds |
| Legacy 13-accession application pilot | 13/13 completed | Output and workflow smoke check |
| Environmental rainbow trout case study | 30/30 completed | All 30 predicted potentially suitable with exploratory readiness |
| Glioblastoma case study | 82/82 completed with default inputs and 82/82 with enrichment | All 82 predicted potentially suitable with exploratory readiness in both runs |
| Historical software assessment | 371 tests passed | Supplementary Data 2 live-examples assessment |
| Initial expanded-benchmark fix software suite | 401 passed, 1 skipped | Optional PDF test skipped |
| Refined expanded-benchmark fix software suite | 410 passed, 1 skipped | Optional PDF test skipped |
| Prior corrected revision software suite | 418 passed, 1 skipped | Optional PDF test skipped |
| Final revision software suite | 441 passed, 1 skipped | Optional PDF test skipped because `pypdf` was unavailable |

Historical live source studies, case studies, timing and software tests have their own denominators. Sources Supplementary Data 2 `live-200.zip/summary.json`, `live_examples/ASSESSMENT.txt`, the WSL repository's `evaluation/frozen_evaluation_panel.csv`, `benchmark/results/benchmark_results.csv`, `case_studies/*/results/scout_summary.csv` and expanded-benchmark test logs, [prior test log](expanded_6050/verified_full_test_results.txt) and [final test log](reviewer_closure/final_test_results.txt).

## 8. Source-text coverage and reference status

| Evidence check | Result |
| --- | --- |
| Protocol wording in 36 SRA RNA-related experiments | Strand wording 4/36, poly(A) 2/36, depletion 1/36 |
| Wording in 50 GEO sample descriptions | Stranded 15/50, unstranded 2/50, poly(A) 8/50, depletion 2/50, single cell 16/50, single nucleus 4/50 |
| Latest independent reviewer packets | 333 cases per reviewer, zero completed rows recorded, 999 pending case-endpoint decisions |
| Original 1,210-project independent review | Zero completed reviewer rows recorded, 3,630 pending case-endpoint decisions |

Wording counts can overlap. Accuracy for strandedness, RNA selection, submission errors and independently adjudicated readiness remains unestimated in these results. Sources revised V4 manuscript, [latest review readiness](reviewer_verification/independent_review/audit/review_readiness.json) and [original review readiness](heldout_20261211/audit/review_readiness.json).
