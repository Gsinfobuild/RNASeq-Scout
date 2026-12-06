# Independent held-out validation protocol

This folder provides a protocol and blank templates. It contains no fabricated reviewer labels or performance results.

## Freeze before review

1. Choose a panel of accessions that was not used for rule development, debugging, tuning, or prior accuracy reporting. Record the selection date, query, inclusion/exclusion rules, accession list, and code commit.
2. Run the frozen release once and save one row per accession and endpoint in `predictions_template.tsv` format. Do not rerun or tune against the held-out reference labels.
3. Give each reviewer the source records and a written endpoint definition. Hide Scout predictions, earlier benchmark files, and the other reviewer's labels. Ask reviewers to cite a source record and field or publication passage for each assignment.
4. Preserve uncertain and conflicting cases as explicit labels. Do not drop them because they disagree with the software. Adjudicate disagreements with a third reviewer or documented joint review and retain both original labels.
5. Record reviewer exposure to accessions and source records. If an accession was previously reviewed or used during development, exclude it from the primary held-out analysis and report it separately.

## Score

Use `scripts/score_independent_validation.py` to compare frozen predictions with the adjudicated reference file. The scorer requires a one-to-one accession/endpoint key match, reports exact agreement after trimming surrounding and repeated whitespace (label case is preserved), Wilson 95% confidence intervals for each endpoint, and a reference-by-prediction confusion matrix. Report panel size and all exclusions with the results. Exact agreement is not evidence of clinical or biological validity, and confidence intervals do not correct for reviewer bias or a nonrepresentative panel.

Example:

```bash
python scripts/score_independent_validation.py \
  --predictions evaluation/independent_validation/predictions.tsv \
  --references evaluation/independent_validation/references.tsv \
  --output evaluation/independent_validation/score.json
```

The reference file should contain `accession`, `endpoint`, `reference`, `reviewer_id`, `evidence_note`, and `adjudication_status`. Do not use this protocol to claim a target accuracy before the panel is reviewed and the results are computed.
