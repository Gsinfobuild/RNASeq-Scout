# Benchmark findings and manuscript text

The final revision completed all 6,050 inspections and was compared with a rule using the submitted library strategy, source and selection. The verification panel used new projects within the reserved cohort. A source-evidence rubric was applied before any predictions were examined for these projects. The results below are provisional. Independent adjudication is pending.

## 1. Distinguishing bulk RNA-seq from near neighbors

We expanded the benchmark to one indexed experiment from each of 6,050 distinct BioProjects, including 5,000 bulk candidates and 1,050 hard near neighbors. The near neighbors include single-cell, single-nucleus, small-RNA, targeted, ribosome-profiling, RNA enrichment and long-read assays. In the separate verification panel, 112 of 168 near-neighbor records had an assessable source label. Two of those 112 supported conventional bulk compatibility despite selection from near-neighbor projects. The final Scout agreed with 79/112 near-neighbor labels, compared with 39/112 for the structured rule. The 56 unresolved source records remain in the verification file and the blinded review packets.

The tool now distinguishes an indexed V(D)J library from the companion single-cell gene-expression workflow, recognizes targeted AmpliSeq and TempO-Seq libraries, and identifies ribosome profiling when a generic submitted strategy is supported by a matching indexed protocol. This benchmark still found harder ribosome-profiling, enrichment and targeted cases that require closer review.

## 2. Increasing the number of RNA-seq experiments

The initial 100-experiment development comparison contained twelve records submitted as RNA-Seq. Its 94/100 strategy-only and 96/100 strategy-plus-source results are reported as development comparisons. The expanded replay covers 6,050 projects, including 4,840 beyond the previous 1,210-project panel. The new verification comparison includes 212 assessable modality and compatibility records. In the 100 source-supported bulk cases selected for suitability, both the structured rule and revised Scout agreed with all 100 compatibility labels. The near-neighbor comparison evaluates a different and more difficult decision.

## 3. Reporting a defensible suitability denominator

The manuscript's 7/9 (77.8%) result still describes the original reference-compatible subgroup. The new group-reanalysis comparison uses 100 separate, source-supported bulk projects. It keeps all 100 cases in the denominator when comparing Scout with the locked source rubric.

| Provisional source label | Cases | Original Scout agreed | Final Scout agreed |
| --- | ---: | ---: | ---: |
| Potentially suitable | 91 | 88 | 91 |
| Suitable | 9 | 0 | 3 |
| All compatible cases | 100 | 88 | 94 |

The final Scout called the other six reference-suitable cases potentially suitable. The 94/100 result measures agreement with the provisional labels. The number of cases assigned the strongest suitability label is a separate result. The benchmark evaluates what can be supported from deposited metadata for planning a group comparison. Read quality and the suitability of a particular biological contrast require further evidence.

Scout now requires an addressable run, organism, layout and documented biological replication by group to issue its strongest suitability label. It recognizes explicit per-group counts, enumerated treatment and control replicates, and stated factorial designs whose counts match the stated total. It preserves uncertainty when the indexed evidence supplies only a replicate identifier, technical repetition or ambiguous study context.

## 4. Independent validation

We prepared two prediction-blinded reviewer packets with different worksheet orders for the same 333 distinct verification projects. Each packet includes accession-level source evidence and worksheets for modality, bulk compatibility and suitability. The packets include 65 additional bulk candidates beyond the 100-case provisional suitability set. These candidates give reviewers room to establish an independent denominator when some cases are uncertain or ineligible. A separate adjudication file holds the original reviewer judgments and the rationale for resolving disagreements.

Independent reviews, inter-reviewer agreement and adjudicated results remain pending. The original 49-case disagreement audit was conducted after predictions were visible and remains preliminary. The new rubric comparisons provide separate evidence and are also provisional.

## 5. Added value beyond the structured fields and Fig. 1B

Figure 1B retains SRX13200956. The case traces an accession to the matched GEO sample and uses evidence specific to that library to explain the workflow choice. The broad RNA-Seq strategy and transcriptomic source leave the bulk versus cell-resolved distinction open. The revised classifier requires library-specific context before allowing a linked assay to change the call. For sparse targeted RNA records, a project hint may trigger retrieval of the exact SRA experiment package. Scout routes the library only when that package supplies assay evidence for the indexed experiment. The live retrieval check recovered explicit TempO-Seq library descriptions for ERX7250282 and ERX7325507. [Fig. 1B SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX13200956) · [ERX7250282](https://www.ncbi.nlm.nih.gov/sra/ERX7250282) · [ERX7325507](https://www.ncbi.nlm.nih.gov/sra/ERX7325507)

In the 212 assessable cases, both methods matched the provisional compatibility labels in 137 cases. Only Scout matched in 42 and only the structured rule matched in two. Neither matched in 31. Scout therefore agreed in 179/212 cases and the structured rule agreed in 139/212. Broad modality agreement was 177/212 and 136/212, respectively. The local case-level table preserves the evidence for both gains and losses.

## Manuscript-ready follow-up text

**Methods.** We replayed RNASeq Scout and a comparator using submitted library strategy, source and selection over 6,050 indexed SRA experiments from distinct BioProjects. We assembled a verification panel from previously unused reserved projects. The panel included 100 source-supported bulk experiments and 168 near-neighbor experiments, with 24 candidates in each of seven assay families. A prespecified reference rubric captured evidence from deposited experiment descriptions, protocols and verified linked study designs. We locked the rubric labels before comparing predictions for these projects. Two independent reviewer worksheets were prepared for later adjudication.

**Results.** Scout completed all 6,050 inspections. Among 212 verification cases with assessable provisional references, compatibility agreement was 179/212 for Scout and 139/212 for the structured rule. Broad modality agreement was 177/212 and 136/212, respectively. Suitability agreement was 94/100 among the 100 source-supported compatible cases. Scout agreed in 91/91 potentially suitable cases and 3/9 suitable cases, assigning the other six a potentially suitable label.

**Limitations.** These agreement estimates describe the selected source-rubric panel. Independent reviewer labels and adjudication are pending. The rubric could not resolve 56 near-neighbor records. The tool tended to retain uncertainty for some designs whose replication and sample assignments were documented using prose or appeared only in the study record. The original 7/9 development result and the subsequent 100-case rubric comparison used distinct reference procedures.
