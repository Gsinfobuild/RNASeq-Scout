# Blinded review of public accession metadata

The coordinator distributes cases.tsv and one blank review file per reviewer. Keep the two reviews separate. Do not share model outputs, computed labels, benchmark scores or the other reviewer's decisions. Use the case identifier to join rows. The two files have different row orders.

## What to record

Review the indexed experiment, the submitted sample details and verified links to the same experiment. Follow the public record to the study description and any supporting primary publication. Record an evidence URL and a brief reason for each decision. Keep the experiment separate from any companion assays in the project. If the link is uncertain, leave that inference unresolved.

* Use a consistent, unique reviewer ID. Keep all case keys, column names and rows intact. Save as UTF-8 TSV.
* Use **compatible**, **incompatible** or **unresolved** for suitability of the assay for a conventional bulk RNA expression workflow. Record incompatible for an explicitly specialized assay. Conflicting evidence or an uninformative strategy alone warrants unresolved.
* For compatible assays, use **suitable** for metadata with an addressable public run, organism, layout and explicit evidence for independent biological replication by group. Use **potentially_suitable** for a plausible dataset with important design gaps, **insufficient_information** when basic run or organism evidence is absent, or **unresolved** for conflicts you cannot resolve. For any other compatibility class use **out_of_scope**. Suitability assesses the information in the record. It does not establish read quality or fitness for a specific scientific analysis.
* In the remaining five columns give the single reported sample condition, explicit control status, treatment, time point and replicate label. Use **unresolved** when ambiguous or missing. Retain identifiers and units. Keep sample age separate from time point. Do not infer independent replication from run counts.
* Record where you found the evidence in **evidence_url** and what supports the label in **reason**. Use no tab characters within a field.

## Coordinator

Run `python review.py <review-folder>` after both complete files have been returned under the original names. The program requires distinct reviewer IDs and complete decisions. It creates a blank review_C.tsv for conflicts only. Give reader C the corresponding accession list and that file. After an independent third review, run `python review.py <review-folder> --third <review-folder>/review_C.tsv`. The original submissions must remain available. An existing decisions file will not be overwritten.

Check authorship, independence and evidence quality separately. The script cannot certify these. Preserve unresolved outcomes and calculate human-reference scores in a separate analysis from the provisional tables.
