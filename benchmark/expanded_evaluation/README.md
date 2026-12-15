# RNASeq Scout benchmark expansion

15 December 2026 · Provisional metadata evaluation · Independent human adjudication pending

**Scout identified 1,687 of 1,811 specialized RNA assays as incompatible with a conventional bulk workflow.** The structured-field rule identified 1,236. On 1,585 additional provisionally compatible projects, Scout matched 1,567 labels and the rule matched 1,547. The largest remaining weakness is recognizing positive evidence of suitability. Even after correction, Scout identified only 11 of 25 positive cases using SRA alone in the additional cohort.

## What changed

| Weakness in the previous benchmark | Change in this evaluation | Limit that remains |
| --- | --- | --- |
| The 500-case near-neighbor benchmark informed development and included only nine compatible labels. | Separate previously unused projects from historical ones. Run the same detailed inspection and three-field rule on each assessable accession. Include 1,811 specialized assays and 1,585 bulk controls in the additional cohort. | The records come from earlier discovery waves. Automated labels and Scout use some of the same evidence. |
| Nine positive labels supported the historical 94/100 suitability score. | Include every provisionally compatible project. Report positive recall, precision, out-of-scope predictions and a constant classifier. Read the exact experiment methods for group replication. | Most SRA-only references say potentially suitable. Positive calls remain harder to recover. |
| A 100-case design benchmark had few specific values for several fields. | Evaluate both directions across 4,402 linked samples. Withhold BioSample attributes, then rerun with and without verified GEO evidence. | Many repositories repeat the same values. Only 228 projects in the masked assessment have at least two labeled fields. |

## Accounting for the sample

One indexed experiment represents one distinct BioProject. The 15,873 projects include the archive. The supplemental tests reuse these same records.

| Stage | Additional | Historical archive |
| --- | ---: | ---: |
| Selected and replayed | 9,823 | 6,050 |
| Missing project ID or discrepant sample ID in the SRA summary | 5 | 0 |
| Passed identity checks | 9,818 | 6,050 |
| No clear compatibility reference after identity checks | 6,422 | 1,953 |
| Assessable compatibility | 3,396 | 4,097 |
| Provisional bulk controls | 1,585 | 3,282 |
| Provisional incompatible neighbors | 1,811 | 815 |

The two cohorts supply **7,493 assessable compatibility references**. Coverage is 34.6% of selected additional projects and 67.7% of the archive. Scores describe only the assessable subsets. The five quarantined records were already unresolved. No replacement records were drawn. [Identity exceptions](current/identity_audit.tsv) and [unresolved reasons](current/summary.json) are retained. All 15,873 SRA inspections returned an output. An output can contain missing information or an uncertain call.

## 1. Compatibility and modality

The comparator uses only library strategy, source and selection. Scout also sees deposited titles, descriptions, methods and available sample attributes. In the primary comparison GEO was withheld from both methods. Results use the same reference cases for each paired comparison. Uncertain and failed calls count as misses.

| Additional projects | Scout | Structured rule | Scout agreement, Wilson 95% interval |
| --- | ---: | ---: | ---: |
| Compatibility overall | 3,254/3,396 (95.82%) | 2,783/3,396 (81.95%) | 95.09–96.44% |
| Compatible controls | 1,567/1,585 (98.86%) | 1,547/1,585 (97.60%) | 98.21–99.28% |
| Incompatible neighbors | 1,687/1,811 (93.15%) | 1,236/1,811 (68.25%) | 91.90–94.23% |
| Broad RNA-Seq strategy and transcriptomic source | 1,851/1,965 (94.20%) | 1,547/1,965 (78.73%) | 93.08–95.15% |
| Broad modality across all assessable cases | 3,248/3,396 (95.64%) | 2,777/3,396 (81.77%) | 94.90–96.28% |

Scout matched 471 compatibility labels missed by the structured rule. The rule had no exclusive matches in this cohort. Both methods missed the other 142 cases. Scout had 31 uncertain calls. Among incompatible cases, Scout labeled 94 compatible and left 30 uncertain. Among compatible controls, it labeled 17 incompatible and left one uncertain. The broad-strategy subset helps isolate cases where a general RNA label provides limited guidance.

| Incompatible family | Additional Scout | Additional structured | Archive Scout, SRA only |
| --- | ---: | ---: | ---: |
| Small RNA | 640/677 | 552/677 | 112/135 |
| RNA immunoprecipitation or enrichment | 461/488 | 432/488 | 108/151 |
| Single cell | 276/297 | 120/297 | 68/80 |
| Ribosome profiling | 188/217 | 24/217 | 96/135 |
| Targeted | 56/65 | 49/65 | 129/137 |
| Single nucleus | 59/59 | 58/59 | 93/99 |
| Long read | 7/8 | 1/8 | 76/78 |

Only eight additional long-read labels were available. Their observed 87.5% agreement has a 52.91–97.76% Wilson interval. On the archive, Scout matched 3,961/4,097 SRA-only labels versus 3,564/4,097 for the rule. There were 402 Scout-only and five rule-only matches. These comparisons use the same compatibility classifier before and after the changes. No project-level compatibility prediction changed.

## 2. Suitability within provisional bulk controls

A suitability reference was assigned to **every** compatible control before running Scout. If Scout rejected that accession as incompatible, the suitability score records a miss. “Suitable” refers to metadata support for further consideration. Suitability for a particular research question and read quality were not evaluated.

| Evidence available to Scout | Overall before | Overall after | Always potentially suitable | Positive recall before | Positive recall after | Positive precision after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Additional SRA | 1,544/1,585 | 1,554/1,585 | 1,559/1,585 | 1/25 | 11/25 (44.00%) | 11/11 |
| Archive SRA | 2,979/3,282 | 2,993/3,282 | 2,956/3,282 | 26/326 | 40/326 (12.27%) | 40/40 |
| Archive SRA with GEO available | 3,090/3,282 | 3,107/3,282 | 2,956/3,282 | 142/326 | 160/326 (49.08%) | 160/166 |

The additional reference contains 25 suitable, 1,559 potentially suitable and one insufficient-information label. **The constant rule scores higher overall than revised Scout on additional SRA data**, 98.36% versus 98.04%, while identifying no positive cases. Report the positive denominator alongside overall agreement. Positive precision here is conditional on membership in the provisional bulk panel.

The archive reference uses linked evidence where available in both rows. The comparison measures the effect of giving Scout access to that context. On the linked archive, the code change corrected 22 suitable cases, lost four previously matched suitable cases and introduced one additional false positive. The revised version produced six false positives in total. The conservative replication check can disagree with the broader historical rubric. This difference needs human assessment.

The targeted implementation now considers exact SRA experiment methods and additional explicit group-first descriptions. It checks for unsupported, conflicting, technical-only or ambiguous replication evidence. These changes followed examination of the first run. Their gains are development results.

### Supplementary linked GEO assessment

This analysis was added after the primary replay. It includes every additional provisional bulk experiment whose title named a GSM, regardless of the first prediction. All 853 sample records and 848 distinct first-listed series were retrieved. The reference required an exact experiment link and reciprocal series membership to use series evidence. There were 849 confirmed links. All four unconfirmed cases stayed in the denominator.

GEO evidence changed 62 provisional suitability labels. Both modes below are evaluated against the **same enriched reference**, which contains 68 suitable cases and 785 potentially suitable cases.

| Scout route | Overall | Positive recall | Positive precision |
| --- | ---: | ---: | ---: |
| SRA alone | 784/853 (91.91%) | 0/68 | Undefined, no positive calls |
| SRA with linked GEO | 811/853 (95.08%) | 28/68 (41.18%) | 28/29 (96.55%) |

The paired result was 28 gains and one loss. The positive recall interval is 30.26–53.04%. Among the 849 confirmed links, agreement was 807/849 with GEO and 780/849 without it. The 853 projects are a subset of the 1,585 additional controls. This exploratory comparison measures the benefit of providing the same linked evidence used by the rubric. It is separate from the primary SRA-only result.

## 3. Sample design and recovery of missing attributes

The archive provides 4,402 verified SRA experiment–GEO sample pairs. A field enters its denominator only when an explicit, unambiguous label is available in the reference. The two directions share projects. The masking experiment removes the SRA sample attribute list for every pair while retaining other indexed metadata. It compares two routes through the revised tool.

| Field | SRA against GEO | GEO entry against SRA | Masked SRA without GEO | Masked SRA with GEO |
| --- | ---: | ---: | ---: | ---: |
| Condition | 131/132 | 131/131 | 0/131 | 131/131 |
| Control | 95/99 | 95/98 | 40/98 | 95/98 |
| Treatment | 1,340/1,401 | 1,340/1,395 | 0/1,395 | 1,340/1,395 |
| Time point | 316/316 | 316/316 | 58/316 | 316/316 |
| Replicate status | 95/95 | 95/95 | 40/95 | 95/95 |
| All labeled fields on a project | 1,736/1,802 | 1,736/1,794 | 69/1,794 | 1,736/1,794 |
| All labeled fields on projects with two or more | 220/228 | 220/228 | 3/228 | 220/228 |

Of 2,043 GEO field labels, 2,034 were explicitly present in SRA with the same normalized label. For the remaining nine, SRA-only Scout recovered zero. No project had five explicit SRA labels. The masking result measures recovery of duplicated public information. It does not support an inference claim when neither source supplies a label.

The fallback uses sample characteristics from one verified GSM only when primary attributes are absent. It checks experiment or run relationships, sample identifiers and ambiguous links. It keeps deposited metadata separate and records provenance in the design output.

Additional direct SRA extraction checks matched 164/164 conditions, 94/101 controls, 2,041/2,132 treatments, 349/350 time points and 418/418 replicate statuses. These checks measure extraction from the same source used to define the expected value.

## Procedure and limits

* The selection audit starts with 71,499 archived package records. Eligibility checks include the historical organism and exclusion rules, experiment, study, project, run and RNA metadata. Prior identifiers and sufficiently long duplicate study titles are excluded. Stable identifier hashing selects one experiment per project. The [acquisition counts](acquisition.json) record 9,927 distinct candidates and 104 further duplicate exclusions. Project separation does not guarantee different investigators, publications or acquisition protocols.
* The provisional assay rules examine the indexed experiment and sample titles and deposited methods. The study title can veto a bulk assignment. An ambiguous or absent signal remains unresolved. The discovery category, structured baseline prediction and Scout result do not supply the reference. Shared source language can inflate agreement. The suitability rule is the historical source rubric, which can accept broader descriptions of replication than Scout.
* The pipeline freezes the inputs and references separately, runs production `RNASeqNavigator.inspect` offline, checks identifiers and hashes, then scores predictions. The SRA route uses detailed inspection with sample attributes reconstructed from frozen submissions. The GSM entry route receives no BioSample enrichment. Publications are disabled. Network fallbacks are blocked in replay. Archive-linked mode permits cached GEO records. Missing record warnings are retained. These runs evaluate classification and information recovery on snapshots. Live service availability, full series aggregation and PDF completeness are outside the scores.
* Wilson intervals quantify binomial variation for each displayed proportion. Exact two-sided paired McNemar results in the tables are descriptive, with no multiplicity adjustment. Neither calculation addresses selection or systematic labeling error. Field agreement ignores case and repeated whitespace. Missing predictions do not receive credit.
* The first replay used `3220ad1`. Both versions use identical frozen primary references. [Previous scores](before/scores.tsv), [revised scores](current/scores.tsv), [confusion counts](current/confusion.tsv), [masked scores](current/masked/scores.tsv) and [linked follow-up](current/linked_bulk/scores.tsv) are separate. Historical 7/9, 94/100 and 500-project panels keep their original definitions. The 49-case audit remains preliminary.

## Download the benchmark results

The [case-level results archive](benchmark-results.zip) contains the frozen provisional references, before-and-after predictions, project comparisons, aggregate tables and test results. Check the [SHA-256 digest](SHA256SUMS.txt) after downloading. The archive exposes the labels and predictions. Keep it separate from blinded reviewer materials.

## Reproduction and review

Use Linux or WSL, a clean checkout of this version and a configured Scout Python environment. The recorded run used CPython 3.14.7. Extract the separate reproduction bundle so that `frozen/archive` and `frozen/additional` are adjacent. From the repository root, choose a new destination.

```bash
bash benchmark/expanded_evaluation/reproduce.sh /path/to/frozen /path/to/new-output
python -m pytest tests -q
```

The reproduction script rebuilds the primary and supplementary tables from the frozen public metadata and compares them with this version. The larger discovery cache is needed only to reselect the cohort via `acquire.py`. The snapshots begin after selection. To refresh the optional linked data separately, `linked_sources.py` requires an NCBI contact in the environment. Reproduction needs no credentials.

The separate blind packet covers 15,868 identity-verified projects, including unresolved cases. See [review instructions](REVIEW.md). The pipeline supports two independent submissions and a third conflict review. No completed human labels were supplied or inferred. The provisional score tables remain separate from any later decisions.
