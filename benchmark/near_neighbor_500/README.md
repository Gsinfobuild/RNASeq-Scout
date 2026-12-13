# RNASeq-Scout 500-project near-neighbor benchmark

**Preliminary development benchmark. Independent adjudication is pending.**

Revised Scout agreed with **453 of 500 provisional bulk-compatibility labels (90.6%)**. The previous release agreed with 369 (73.8%) and the structured-field rule agreed with 205 (41.0%). All three agreed with the 100 separate conventional bulk controls. The target of 500/500 was missed by 47. The numbers measure whether the indexed library fits a conventional bulk workflow. They do not measure exact assay identification or experimental design suitability.

## Results on identical records

| Panel | Structured fields | Scout before | Scout revised | Revised agreement |
|---|---:|---:|---:|---:|
| Historical near neighbors | 39/112 | 79/112 | 95/112 | 84.8% |
| Additional projects | 166/388 | 290/388 | 358/388 | 92.3% |
| All near neighbors | 205/500 | 369/500 | 453/500 | 90.6% |
| Separate conventional bulk controls | 100/100 | 100/100 | 100/100 | 100% |

| Discovery stratum | Structured fields | Scout before | Scout revised | Calls requiring review | All mismatches |
|---|---:|---:|---:|---:|---:|
| Long reads | 2/42 | 42/42 | 42/42 | 0 | 0 |
| Ribosome profiling | 5/84 | 37/84 | 58/84 | 9 | 26 |
| RNA immunoprecipitation | 62/84 | 62/84 | 79/84 | 3 | 5 |
| Single cell | 5/52 | 40/52 | 47/52 | 1 | 5 |
| Single nucleus | 51/81 | 74/81 | 80/81 | 1 | 1 |
| Small RNA | 53/84 | 66/84 | 74/84 | 5 | 10 |
| Targeted assays | 27/73 | 48/73 | 73/73 | 0 | 0 |
| **Total** | **205/500** | **369/500** | **453/500** | **19** | **47** |

The discovery stratum describes how a candidate was found. A targeted genomic panel can correctly be excluded from a conventional RNA workflow without being classified as targeted RNA. All 19 uncertain calls count as mismatches. The other 28 mismatches were provisionally incompatible libraries for which Scout returned compatible.

## Interpretation

The 500 include 491 provisionally incompatible libraries and nine compatible comparators. A blanket rejection rule would reach 491/500 and lose all nine comparators and all 100 bulk controls. Class-specific agreement is therefore essential.

| Provisional class | Structured fields | Scout before | Scout revised |
|---|---:|---:|---:|
| Incompatible | 196/491 | 362/491 | 444/491 |
| Compatible within near neighbors | 9/9 | 7/9 | 9/9 |
| Mean of both class agreement rates | 70.0% | 75.8% | 95.2% |

The estimate for the compatible stratum rests on only nine observations. This denominator is distinct from the earlier nine-study suitability analysis.

Compared with the structured rule, Scout alone agreed on 250 projects, the rule alone agreed on two, both agreed on 203 and neither agreed on 45. Compared with prior Scout, the revision gained 87 agreements and lost three, a net gain of 84 projects or 16.8 percentage points.

## What changed in Scout

- The SRA parser retains the submitted library name. Exact experiment methods are stored separately from the summary protocol, with both available in the evidence ledger.
- Scout checks verified GEO sample links before looking up missing methods on an exact SRA experiment. The extra lookup is limited to broad strategies with sparse methods and no verified sample protocol. The replay made 117 such lookups across 600 inspections, including 101 on the near-neighbor panel.
- The resolver distinguishes library labels, linked descriptions and methods. It filters negated statements, preserves input and companion roles, and can abstain when multiple arms remain plausible. It never receives a discovery stratum, provisional label or accession-specific override.
- Disabling exact package recovery while keeping the revised classifier and GEO records reduced agreement from 453/500 to 430/500. Recovery added 23 agreements and lost none on this panel, including 17 additions in the targeted stratum.

## Evidence examples

| Experiment | Explanation |
|---|---|
| [ERX4791341](https://www.ncbi.nlm.nih.gov/sra/ERX4791341) | The broad RNA-Seq fields suggested bulk. The exact package described a TempO-Seq library. The revised call was incompatible. |
| [SRX7651778](https://www.ncbi.nlm.nih.gov/sra/SRX7651778) | A linked sample description identified ribosome-protected footprints. The project also included ordinary RNA-seq. |
| [SRX10145776](https://www.ncbi.nlm.nih.gov/sra/SRX10145776) | The linked sample description explicitly identified the bulk arm of a mixed bulk and single-nucleus protocol. Scout recovered the compatible comparator. |
| [SRX3979475](https://www.ncbi.nlm.nih.gov/sra/SRX3979475) | The sample title says bulk. The provisional rubric identified single-cell wording in the shared methods. Scout retained the bulk call, counted here as a disagreement. |
| [SRX32845254](https://www.ncbi.nlm.nih.gov/sra/SRX32845254) | The title describes an RNA-seq library paired with a footprinting library. Scout abstained. This was one of the three losses relative to the prior version. |

The other two losses were [SRX25519893](https://www.ncbi.nlm.nih.gov/sra/SRX25519893), an enrichment input of uncertain preparation, and [SRX24792399](https://www.ncbi.nlm.nih.gov/sra/SRX24792399), an mRNA/lncRNA label with a protocol describing multiple preparations. No disputed reference was edited. Neither the mismatches nor the matches establish the true library roles without independent review.

## Panel construction and limitations

The source archive contains 6,050 distinct BioProjects, including 1,050 near-neighbor candidates. We preserved all 112 assessable near neighbors from the verification panel and its separate 100 conventional bulk controls. The extension excluded the two earlier candidate panels, earlier sampled audits and the original 49-case disagreement audit. Of the remaining 609 near-neighbor candidates, the unchanged source rubric could label 424 and left 185 unresolved. Round-robin allocation across the seven strata with a fixed SHA-256 BioProject order selected 388 and left 36 eligible candidates unused. The other 329 records were previous panel or audit exclusions beyond the 112 retained.

The 388 additions came from 145 reserved, 139 development and 104 original projects in the older archive. They are additional source assessments from an existing archive. The earlier software had already processed the archive. The reference and experiment IDs were frozen before the new comparison. We inspected errors and refined the resolver on this panel. The final results describe development performance.

The provisional rubric uses the discovery stratum and deposited evidence. Scout and the rubric share metadata and assay terminology. Correlated errors and imperfect labels are possible, particularly in shared protocols, kit descriptions and enrichment inputs. A new externally sampled and independently labeled cohort is needed to estimate generalization. The blank forms are preparation for review only.

## Reproduce the comparison

The baseline release is commit `858bc0557fbd78a073d0569868713f048bcf4077`. The previous Scout and structured predictions were replayed and matched the archived compatibility decisions on all 600 experiments. All inspections used frozen SRA summaries, exact methods and linked GEO records with socket connections disabled. The scores file records package and prediction digests.

One linked GEO sample (GSM4006959 for SRX6656675) was absent from the snapshot. Every replay retained that experiment and used its available SRA metadata. The missing record is logged explicitly.

From the revised repository root, set `ARCHIVE` to the expanded archive directory containing `sources/` and `PREVIOUS` to the earlier checkout. Use the project's Python environment. The separate local reproduction bundle provides these inputs.

```bash
B=benchmark/near_neighbor_500
OUT=$(mktemp -d)
python "$B/replay_panel.py" "$B" "$ARCHIVE" "$PREVIOUS" "$OUT/before.tsv"
python "$B/replay_panel.py" "$B" "$ARCHIVE" . "$OUT/after.tsv"
python "$B/replay_panel.py" "$B" "$ARCHIVE" . "$OUT/no_package.tsv" --mode no_package
python "$B/score_panel.py" "$B" "$OUT" "$OUT"
python "$B/review_packet.py" "$B" "$ARCHIVE" "$OUT/review"
```

To verify selection independently, use `python "$B/freeze.py" "$INPUT_BENCHMARK" "$OUT/rebuilt"` with the archived benchmark directory containing all inputs listed in `freeze.json`. Compare the output digests with the lock. Reviewer forms and blinded evidence are kept apart from the unblinded results.

## Files

- [Detailed scores](scores.tsv) and [confusion counts and receipts](scores.json)
- [Frozen references](reference.tsv), [screening log](screening.tsv) and [input digests](freeze.json)
- [All 600 comparisons](comparisons.tsv) and [47 disagreements](disagreements.tsv)
- [Previous predictions](before.tsv), [revised predictions](after.tsv) and [revised predictions without package methods](no_package.tsv)
- [Regression test report](tests.txt)
