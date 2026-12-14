"""Decision guidance for an accession. Do not infer contrasts from run counts."""


def next_steps(modality, *, partial=False):
    label = str(getattr(modality, "modality", "")).lower()
    family = str(getattr(modality, "workflow_family", "")).lower()
    compatible = getattr(modality, "rna_seq_compatible", None)
    status = str(getattr(modality, "compatibility_status", "")).lower()
    prefix = ["Complete the missing sample records and check whether the remaining libraries use the same assay."] if partial else []
    if "mixed" in label:
        return prefix + [
            "Split the sample map by library type and confirm the purpose of each control.",
            "Inspect a representative experiment from each group before choosing a workflow.",
            "Keep counts from different assay types separate.",
        ]
    if compatible is None or any(word in status for word in ("uncertain", "unknown", "unresolved")):
        return prefix + [
            "Verify the exact library, its protocol and the parent study's design.",
            "Resolve conflicting or missing assay labels before selecting a workflow.",
            "Confirm which files correspond to each sample and which measurements are independent.",
        ]
    if compatible:
        return prefix + [
            "Confirm the reference assembly, annotation, read layout and strandedness. Check FASTQ quality before quantification.",
            "Use aligned reads or a transcript quantifier for expression estimates. If using deposited counts, verify their units and annotation.",
            "For group comparisons, verify donors, biological replicates, batch effects and pairing. Use raw counts for count-based models.",
        ]
    if "single-cell" in label or "single-nucleus" in label:
        return prefix + [
            "Check the assay chemistry, cell barcodes and molecular identifiers. Identify raw reads or a feature-by-cell matrix.",
            ("Check the intronic read policy for nuclei. " if "nucleus" in label else "") +
            "Review cell quality, doublets and ambient RNA before clustering or annotation.",
            "For group comparisons, retain donor and sample identifiers. Consider pseudobulk counts by donor and cell type.",
        ]
    if "ribosome" in label:
        return prefix + [
            "Identify the footprint libraries and their matched RNA controls separately.",
            "Check fragment lengths, reading-frame periodicity and coding-region coverage.",
            "Assess translation only after verifying matched RNA libraries and biological replicates.",
        ]
    if "long-read" in label:
        return prefix + [
            "Confirm the platform and whether the reads are native RNA or cDNA.",
            "Review read lengths and quality, then use a splice-aware long-read workflow.",
            "Check transcript coverage and splice junction support before interpreting isoforms.",
        ]
    if "repertoire" in label:
        return prefix + [
            "Confirm the receptor chains and sample identities.",
            "Use a repertoire workflow to assign clonotypes and inspect productive sequences.",
            "Compare repertoires across independent samples after checking coverage.",
        ]
    if any(word in label for word in ("immunoprecipitation", "enrichment", "crosslink")):
        return prefix + [
            "Distinguish captured fractions from input and background controls.",
            "Choose an enrichment or binding-site analysis appropriate to the assay.",
            "Check control matching and replicate consistency before interpreting enriched regions.",
        ]
    if "targeted" in label and "rna" in label:
        return prefix + [
            "Obtain the exact panel version and probe-to-gene mapping.",
            "Use the panel's counting and quality-control procedure.",
            "Restrict comparisons to measured targets and verify control probes and batches.",
        ]
    if any(word in label for word in ("small rna", "pirna", "mirna", "non-coding")):
        return prefix + [
            "Confirm the RNA class and library size selection.",
            "Check adapter sequences and insert lengths before choosing a compatible reference.",
            "Quantify the intended RNA class and review multi-mapping before comparing samples.",
        ]
    if family == "amplicon" or "amplicon" in label:
        return prefix + [
            "Verify the target and the primer or panel information.",
            "Select the target-specific analysis and check coverage and controls.",
            "Keep these measurements separate from bulk gene-expression counts.",
        ]
    return prefix + [
        "Review the submitted assay and verify its target, controls and file formats.",
        "Select a workflow specific to this assay. Conventional bulk RNA expression analysis does not apply.",
    ]
