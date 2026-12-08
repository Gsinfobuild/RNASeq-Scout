# Mixed SRA and GEO design benchmark

This is a development comparison, with AI-generated reference labels and no independent human adjudication. The records were examined during development. Do not describe these results as independent accuracy, whole-study retrieval success or validation of RNA-seq compatibility.

## Reproduce

From the repository root with the project dependencies installed, extract evaluation/mixed_design/inputs.zip into a new folder named mixed_inputs. Run

    python evaluation/mixed_design/benchmark.py mixed_inputs mixed_results

Use --repo PATH to evaluate another checkout with the same benchmark interface. The baseline is 511c80c. The package also contains the comparison outputs. Import TSV files as text because repository fields can resemble spreadsheet formulas.

## Selection and scoring

The SRA arm retains the existing 50 experiments and five original labels per experiment. The frozen replay runs the public inspection routine with archived sample attributes and publication evidence. The optional live GEO context lookup is disabled. As in the historical benchmark, each field uses the sample value when present and otherwise the design summary.

The GEO arm uses 50 distinct GSE accessions and one GSM per series. On 9 December 2026 local time, the collection script requested the first 150 GEO Series hits for expression profiling by high-throughput sequencing. It ranked the returned identifiers by SHA-256 with a fixed prefix and selected the first 50 with reciprocal Series/sample links. No attempted series was skipped. It selected one sample per series by the same rule. This is a convenience sample of search results. Related series may describe the same project. The GEO files are actual downloaded repository text. Replay restricts the sample list to the selected GSM, invokes the production GEO study parser and sample design extraction, and disables further SRA resolution. It does not run a complete live study inspection. The sources differ in scope, so interpret the two arms separately.

GEO reference labels were assigned by Codex from submitted titles, characteristics and study context. A control requires supporting evidence, not just a wild-type label. A numeric suffix alone need not be a biological replicate. A condition is a candidate group description and several descriptions can be defensible. [absent] means no supported assignment in the reviewed evidence. An empty prediction agrees only with an absent label. Uncertain labels stay in the denominator. Comparisons use the existing field-specific text normalization. Specific-label counts exclude absent, uncertain and not-established reference entries. The older SRA timing labels sometimes describe age, stage or exposure. The timing endpoint therefore does not measure verified harvest time.

One reference correction was made after comparison. GSM9352684 explicitly says rep 3, lane 1. Both versions were rescored with replicate 3 of unspecified type. The original GEO reference is preserved. Using it gives 401/500 before and 449/500 after. No accession was removed based on performance. The rules were refined after reviewing differences, so this panel is unsuitable as a held-out test.

## Results

| Endpoint | Before | Revised | Revised with specific reference |
|---|---:|---:|---:|
| Condition | 66/100 | 86/100 | 77/87 |
| Control | 95/100 | 98/100 | 13/14 |
| Treatment | 84/100 | 90/100 | 39/43 |
| Timing | 70/100 | 82/100 | 31/45 |
| Replicate status | 85/100 | 94/100 | 40/42 |
| Pooled fields | 400/500 | 450/500 | 200/231 |
| All five fields agree | 38/100 | 64/100 | — |

SRA improved from 206/250 to 219/250 and GEO from 194/250 to 231/250. Fifty field decisions gained agreement and none lost it on the corrected reference. All-five agreement includes shared gaps. A match does not necessarily mean a usable assignment. The five judgments within a record are correlated. The next validation should freeze the rules, reserve unrelated studies and use two independent blinded curators.

The historical manuscript figure describes the SRA arm only. Label this mixed analysis separately if reporting it.
