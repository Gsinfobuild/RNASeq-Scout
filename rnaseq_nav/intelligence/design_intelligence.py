"""
RNASeq Scout

Layer 2: Experimental Design Intelligence
==========================================

This module interprets experimental-design information from publicly
available sequencing metadata.

Evidence sources
----------------
1. Experiment title
2. Library construction protocol
3. Run metadata, only for identifying the presence of a sequencing run

Scientific policy
-----------------
The module distinguishes:

1. Observed information
   Explicitly documented in available metadata.

2. Inferred information
   Reasonably suggested by metadata but not explicitly established.

3. Not-established information
   Relevant information was examined but cannot be established.

4. Missing information
   The relevant field is not represented in the available metadata.

The module must not invent:

- biological replicates
- control groups
- treatment assignments
- time points
- statistical contrasts
- DESeq2 design formulas

A sequencing run is never treated as a biological replicate.

A contextual word such as "stress", "infection", "iron", or "detergent"
does not by itself establish a treatment assignment.

Protocol statements are treated as observed evidence only when the
language explicitly supports the interpretation.
"""

from dataclasses import dataclass, field
import re


# ==========================================================
# Data model
# ==========================================================

@dataclass
class ExperimentalDesignInsight:
    """
    Structured interpretation of experimental design metadata.
    """

    condition: str = ""

    control: str = ""

    treatment: str = ""

    time_point: str = ""

    # Explicit BioSample-level annotations. These are kept separate
    # from study-level assignments because one sample does not
    # establish the complete experimental group structure.
    sample_treatment: str = ""

    sample_time_point: str = ""
    sample_time_context: str = ""

    replicate_information: str = ""

    design_description: str = ""

    design_confidence: str = "Insufficient information"

    # Human-readable explanation of the confidence assessment.
    # This does not replace or override the confidence classification.
    confidence_explanation: str = ""

    observed_features: list[str] = field(
        default_factory=list
    )

    inferred_features: list[str] = field(
        default_factory=list
    )

    warnings: list[str] = field(
        default_factory=list
    )

    missing_information: list[str] = field(
        default_factory=list
    )

    sample_condition: str = ""
    sample_control: str = ""
    sample_replicate_status: str = ""
    sample_age: str = ""
    sample_developmental_stage: str = ""
    reported_groups: dict = field(default_factory=dict)


# ==========================================================
# Utility functions
# ==========================================================

def _clean(value):
    """
    Normalize a metadata value to a clean string.
    """

    if value is None:
        return ""

    value = str(value).strip()

    if value.lower() in {
        "",
        "none",
        "null",
        "nan",
        "n/a",
        "na",
        "unknown",
        "not available",
        "not specified",
    }:
        return ""

    return value


def _append_unique(items, value):
    """
    Append a value only once.
    """

    value = _clean(value)

    if value and value not in items:
        items.append(value)


def _get_experiment(metadata):
    """
    Retrieve experiment metadata safely.
    """

    if metadata is None:
        return None

    return getattr(
        metadata,
        "experiment",
        None,
    )


def _get_sample(metadata):
    """
    Retrieve sample metadata safely.
    """

    if metadata is None:
        return None

    return getattr(
        metadata,
        "sample",
        None,
    )


def _get_run(metadata):
    """
    Retrieve run metadata safely.
    """

    if metadata is None:
        return None

    return getattr(
        metadata,
        "run",
        None,
    )


def _collect_observed_metadata(metadata):
    """
    Collect directly observed experiment/sample metadata.

    Construction protocol is preserved as a separate evidence source.
    """

    observed = {}

    experiment = _get_experiment(metadata)
    sample = _get_sample(metadata)

    if experiment is not None:

        fields = [
            "title",
            "library_strategy",
            "layout",
            "platform",
            "library_source",
            "library_selection",
            "instrument",
            "construction_protocol",
        ]

        for field_name in fields:

            observed[field_name] = _clean(
                getattr(
                    experiment,
                    field_name,
                    "",
                )
            )

    if sample is not None:

        observed["organism"] = _clean(
            getattr(
                sample,
                "organism",
                "",
            )
        )

        observed["biosample"] = _clean(
            getattr(
                sample,
                "biosample",
                "",
            )
        )

    return observed


# ==========================================================
# Evidence helpers
# ==========================================================

def _protocol(metadata):
    """
    Return the deposited library construction protocol, if available.
    """

    experiment = _get_experiment(metadata)

    if experiment is None:
        return ""

    return _clean(
        getattr(
            experiment,
            "construction_protocol",
            "",
        )
    )


def _evidence_source_label(source):
    """
    Human-readable evidence source.
    """

    if source == "protocol":
        return "library construction protocol"

    if source == "title":
        return "experiment title"

    return "available metadata"


# ==========================================================
# Condition / Experimental Context
# ==========================================================

def _detect_condition(title, protocol=""):
    """
    Identify an experimental condition or biological context.

    Context does not automatically establish a treatment assignment.

    Returns a concise phrase rather than an entire title/protocol.
    """

    # ------------------------------------------------------
    # Title-level contextual phrases
    # ------------------------------------------------------

    if title:

        # "infected with ... pathogens" establishes a concise
        # pathogen-infection context. Do not use the pathogen
        # descriptor itself as the condition value.
        if re.search(
            r"\binfected\s+with\b.*\bpathogen(?:s)?\b",
            title,
            flags=re.IGNORECASE,
        ):
            return "pathogen infection"

        title_patterns = [
            r"\b([A-Za-z0-9_-]+\s+stress)\b",
            r"\b(stress\s+(?:condition|response))\b",
            r"\b([A-Za-z0-9_-]+\s+starvation)\b",
            r"\b(starvation)\b",
            r"\b(hypoxia)\b",
            r"\b([A-Za-z0-9_-]+\s+hypoxia)\b",
            r"\b([A-Za-z0-9_-]+\s+limitation)\b",
            r"\b(nutrient\s+(?:limitation|deprivation|restriction))\b",
            r"\b(iron\s+(?:stress|limitation|depletion|exposure))\b",
            r"\b(detergent\s+stress)\b",
            r"\b(antibiotic\s+(?:stress|exposure))\b",

            # Prefer explicit infection context over the generic
            # adjective "infected".
            r"\binfected\s+with\s+(?:a\s+)?"
            r"(?:combination\s+of\s+)?"
            r"([A-Za-z0-9_.,\-+\s]+?)(?:\s*$)",

            r"\b(infection)\b",
        ]

        for pattern in title_patterns:

            match = re.search(
                pattern,
                title,
                flags=re.IGNORECASE,
            )

            if match:
                return match.group(1).strip()

    # ------------------------------------------------------
    # Protocol-level explicit contexts
    # ------------------------------------------------------

    if protocol:

        # Explicit pathogen/infection context.
        if re.search(
            r"\b(?:pathogen|pathogens)\b.*\b(?:infect|infection)\b|"
            r"\b(?:infect|infection)\b.*\b(?:pathogen|pathogens)\b",
            protocol,
            flags=re.IGNORECASE | re.DOTALL,
        ):
            return "pathogen infection"

        protocol_patterns = [
            r"\bfirst\s+stressor\b",
            r"\bsecond\s+stressor\b",
            r"\bnematode\s+treatment\b",
            r"\bpathogen\s+(?:infection|treatment)\b",
            r"\bmock\s+treatment\b",
            r"\bexperimental\s+treatment\b",
        ]

        for pattern in protocol_patterns:

            match = re.search(
                pattern,
                protocol,
                flags=re.IGNORECASE,
            )

            if match:
                return match.group(0).strip()

    # Restrict compact genotype labels to an identified gene and sample token.
    label = re.split(r"^GSM\d+:\s*", title or "", flags=re.I)[-1]
    knockout = re.match(r"^([A-Za-z][A-Za-z0-9.-]*)[_ -]KO(?=$|[_ ,;])", label)
    if knockout:
        return knockout.group(1) + " knockout"
    # Preserve an explicitly labeled sample group, including unexpanded group codes.
    group = re.search(r"(?:^|[;,]\s*)(?:condition|experimental group)\s*[:=]\s*([^;,]+)", label, re.I)
    if group:
        return _clean(group.group(1))
    context = re.search(r"\b([A-Za-z][\w.-]*\s+tethering)\b", label, re.I)
    if context:
        return context.group(1)
    age_genotype = re.search(r"(?:^|[_ ,;])(young|aged|adult|old)[_ -]+wt(?:$|[_ ,;])", label, re.I)
    if age_genotype:
        return age_genotype.group(1).lower() + " wild type"

    return ""


# ==========================================================
# Control Detection
# ==========================================================

def _detect_control(title, protocol=""):
    """
    Detect explicitly documented control information.

    The existence of a treatment/stressor does not imply a control.

    Control information is returned only when explicit control or mock
    language is present.
    """

    texts = []

    if title:
        texts.append(("title", title))

    if protocol:
        texts.append(("protocol", protocol))

    if re.search(r"(?:^|:\s*)(?:control[-_]\d+|\d+\s+control)(?=$|[;,])", title or "", re.I):
        return "control"

    patterns = [
        # Mock treatment / mock control
        (
            r"\bmock\s+(?:treatment|control|treated|treatment\s+group)\b",
            "mock treatment",
        ),
        (
            r"\bmock[-\s]?treated\b",
            "mock-treated",
        ),
        (
            r"\bvehicle\s+control\b",
            "vehicle control",
        ),
        (
            r"\buntreated\s+(?:control|samples?|cells?|plants?|groups?)\b",
            "untreated control",
        ),
        (
            r"\bcontrol\s+(?:group|sample|cells?|plants?|condition)\b",
            "control",
        ),
    ]

    for source, text in texts:

        for pattern, label in patterns:

            match = re.search(
                pattern,
                text,
                flags=re.IGNORECASE,
            )

            if match:

                if source == "protocol":

                    return label

                return match.group(0).strip()

    return ""


# ==========================================================
# Treatment Detection
# ==========================================================

def _extract_treatment_agent(value):
    """
    Clean an explicitly captured treatment phrase.
    """

    value = _clean(value)

    if not value:
        return ""

    value = re.sub(
        r"\s+for\s+(?:\d+(?:\.\d+)?\s*)?(?:h|hours?|days?)\b.*$",
        "",
        value,
        flags=re.IGNORECASE,
    )

    value = re.sub(
        r"\s+at\s+day\s+\d+.*$",
        "",
        value,
        flags=re.IGNORECASE,
    )

    # Remove a trailing concentration clause from the treatment agent.
    # Match longer units first and prevent M from matching the m in mg/ml.
    value = re.sub(
        r"\s+at\s+\d+(?:\.\d+)?\s*"
        r"(?:(?:mg/ml|mg/l|ug/ml|µg/ml|μg/ml|ng/ml|ng/l|"
        r"g/l|ppm|ppb|nM|uM|µM|μM|mM|pM)\b|M(?![a-z])|%).*$",
        "",
        value,
        flags=re.IGNORECASE,
    )

    # "stressor" describes the role of the intervention; it is
    # not part of the treatment agent itself.
    value = re.sub(
        r"^stressor\s+",
        "",
        value,
        flags=re.IGNORECASE,
    )

    return value.strip(" ,.;:-")


def _detect_treatment(title, protocol=""):
    """
    Detect an explicit treatment relationship.

    A treatment keyword alone is insufficient.

    The function recognizes treatment only when language establishes
    that experimental material received, was exposed to, was treated
    with, was inoculated with, or otherwise underwent an intervention.

    Protocol evidence has priority over title evidence.
    """

    texts = []

    if protocol:
        # Exclude treatment of extracted material while retaining other clauses.
        protocol = re.sub(
            r"\b(?:RNAs?|DNAs?|cDNAs?|libraries|lysates?|extracts?)\s+"
            r"(?:(?:were|was|are|is)\s+)?treated\s+with\b[^.;\n]*",
            " ", protocol, flags=re.IGNORECASE,
        )
        texts.append(("protocol", protocol))

    if title:
        texts.append(("title", title))

    patterns = [
        # treated with X
        r"\btreated\s+with\s+(.+?)(?=\.(?!\d)|[,;:\n]|$)",

        # treatment with X
        r"\btreatment\s+with\s+([^,.;:\n]+?)(?=\s+was\s+(?:performed|applied|administered)\b|[,.;:\n]|$)",

        # exposed to X
        r"\bexposed\s+to\s+([^,.;:\n]+)",

        # exposure to X
        r"\bexposure\s+to\s+([^,.;:\n]+)",

        # X exposure in cells/samples/cultures/plants/etc.
        r"\b([A-Za-z0-9_/-]+(?:\s+[A-Za-z0-9_/-]+)?)"
        r"\s+exposure\s+in\s+"
        r"(?:cultured\s+)?(?:cells?|samples?|cultures?|organisms?|plants?|seedlings?)\b",

        # received X
        r"\b(?:animals?|mice|rats|subjects?|donors?|participants?|cells?|plants?|cultures?|seedlings?|samples?)\s+received\s+([^,.;:\n]+)",

        # X treatment was performed
        r"\b([A-Za-z0-9_/-]+(?:\s+[A-Za-z0-9_/-]+)?)"
        r"\s+treatment\s+was\s+(?:performed|applied|administered)\b",

        # treatment was performed with X
        r"\btreatment\s+was\s+(?:performed|applied|administered)"
        r"\s+(?:with|using)\s+([^,.;:\n]+)",

        # X treatment was given
        r"\b([A-Za-z0-9_/-]+(?:\s+[A-Za-z0-9_/-]+)?)"
        r"\s+treatment\s+was\s+given\b",

        # inoculated with X
        r"\binoculated\s+with\s+([^,.;:\n]+)",

        # inoculation with X
        r"\binoculation\s+with\s+([^,.;:\n]+)",

        # X-treated cells/samples/plants/etc.
        r"\b([A-Za-z0-9_/-]+(?:\s+[A-Za-z0-9_/-]+)?)"
        r"[-\s]treated\s+"
        r"(?:cells?|samples?|cultures?|organisms?|plants?|seedlings?)\b",

        # X-inoculated
        r"\b([A-Za-z0-9_/-]+(?:\s+[A-Za-z0-9_/-]+)?)"
        r"[-\s]inoculated\s+"
        r"(?:cells?|samples?|cultures?|organisms?|plants?|seedlings?)\b",

        # X-inoculated as an experiment label
        r"\b([A-Za-z0-9_/-]+)-inoculated\b",
    ]

    for source, text in texts:

        for pattern in patterns:

            match = re.search(
                pattern,
                text,
                flags=re.IGNORECASE,
            )

            if not match:
                continue

            if source == "protocol" and re.search(
                r"\b(?:RNase\s+[AH]|DNase\s+I|dsDNA\s+Fragmentase|primary antibodies)\b",
                match.group(0), re.I
            ):
                # Only exclude a reagent in a library-preparation context.
                start = max(text.rfind(".", 0, match.start()), text.rfind(";", 0, match.start())) + 1
                clause = text[start:match.end()]
                if re.search(r"chromatin|elut(?:ed|ion)|bisulfite|coverslip|libraries|library", clause, re.I):
                    continue

            if match.lastindex:

                value = _extract_treatment_agent(
                    match.group(match.lastindex)
                )

                if value:

                    # Explicit inoculation relationship
                    if re.search(
                        r"inoculat",
                        match.group(0),
                        flags=re.IGNORECASE,
                    ):
                        return value + " inoculation"

                    return value

            matched = match.group(0).strip()

            if matched:
                return matched

    return ""


# ==========================================================
# Time Point Detection
# ==========================================================

def _detect_time_point(title, protocol=""):
    """
    Detect explicitly documented sampling time information.

    Unlike title-only detection, protocol evidence can establish
    day-based sampling schedules.

    Examples:

        6h
        24 hours
        day 3
        days 1, 2, 3
        post 1, 2, 3, 4, 5 day
        time point
    """

    texts = []
    if title:
        # Library preparation durations may appear beside a biological time point.
        title = re.sub(
            r"\b\d+(?:\.\d+)?\s*(?:hours?|h)\s+(?:adapter\s+)?ligation\b"
            r"|\b(?:adapter\s+)?ligation\s+(?:for\s+)?\d+(?:\.\d+)?\s*(?:hours?|h)\b",
            " ", title, flags=re.IGNORECASE,
        )
        texts.append(("title", title))
    if protocol:
        # Incubation and sequencing durations do not establish sampling times.
        sampling_phrase = re.compile(
            r"\b(?:sampling|harvested|collected|sampled)\s+(?:(?:at|on|after)\s+)?"
            r"(?:days?\s+[\d, -]+|\d+(?:\.\d+)?\s*(?:hours?|h|days?)\b)"
            r"|\bpost\s+[\d, -]+\s+days?\b", re.I
        )
        culture_time = re.search(
            r"\bat (\d+ days? in vitro)\b[^.;]{0,150}\b(?:collected|harvested)\b",
            protocol, re.I
        )
        if culture_time:
            texts.append(("protocol", culture_time.group(1)))
        for phrase in sampling_phrase.finditer(protocol):
            texts.append(("protocol", phrase.group()))

    # ------------------------------------------------------
    # Protocol: sampling after X days
    # ------------------------------------------------------

    for source, text in texts:

        match = re.search(
            r"\bpost\s+"
            r"((?:\d+(?:\s*,\s*|\s+and\s+|\s*-\s*)?)+)"
            r"\s*day(?:s)?\b",
            text,
            flags=re.IGNORECASE,
        )

        if match:

            values = _clean(
                match.group(1)
            )

            if values:
                return "Post-treatment days " + values

        match = re.search(
            r"\bsampling\s+(?:at|on)\s+"
            r"((?:day|days)\s+[^.;\n]+)",
            text,
            flags=re.IGNORECASE,
        )

        if match:
            return _clean(match.group(1))

        match = re.search(
            r"\b(?:at|on)\s+day\s+(\d+(?:\s*[-,]\s*\d+)*)\b",
            text,
            flags=re.IGNORECASE,
        )

        if match:
            return "Day " + _clean(match.group(1))

        # --------------------------------------------------
        if source == "protocol" and "days in vitro" not in text.lower() and "day in vitro" not in text.lower():
            day = re.search(r"\b(?:day\s+(\d+)|(\d+)\s+days?)\b", text, re.I)
            if day:
                return "Day " + (day.group(1) or day.group(2))

        if source == "title":
            age_code = re.search(r"(?:^|:\s*|\bin\s+)((?:PN|E)\d+(?:\.\d+)?)\s+(?=[a-z])", text)
            if age_code:
                return age_code[1]
            stage = re.search(r"\b(\d+[- ]cell stage)\b", text, re.I)
            if stage:
                return stage.group(1)
            day = re.search(r"(?:^|[ _,;:-])(?:day\s*|D)(\d+)(?=$|[ _,;:-])", text, re.I)
            if day:
                return "Day " + day.group(1)
            developmental_time = re.search(r"\b(\d+dAE)\b", text, re.I)
            if developmental_time:
                return developmental_time.group(1)
        elif re.search(r"\bdays? in vitro\b", text, re.I):
            return text.strip()

        # Hour-based time points
        # --------------------------------------------------

        match = re.search(
            r"\b(\d+(?:\.\d+)?\s*h)\b",
            text,
            flags=re.IGNORECASE,
        )

        if match:
            return match.group(1)

        match = re.search(
            r"\b(\d+(?:\.\d+)?\s+hours?)\b",
            text,
            flags=re.IGNORECASE,
        )

        if match:
            return match.group(1)

        if re.search(
            r"\btime\s+point\b",
            text,
            flags=re.IGNORECASE,
        ):
            return "Time point mentioned"

    return ""


# ==========================================================
# Replicate Assessment
# ==========================================================


_TREATMENT_KEYS = {"treatment", "treatment group", "drug treatment", "treatment agent",
                   "intervention", "stimulus", "stimulation", "exposure", "drug"}
_TIME_KEYS = {"time", "timepoint", "time point", "sampling time", "collection time",
              "harvest time", "sampling time point", "time of collection", "time after treatment",
              "time post treatment", "differentiation day", "collection day", "sampling day"}
_GROUP_KEYS = {"condition", "experimental condition", "experimental group", "study group",
               "group", "sample group", "biological condition", "phenotype group"}


def _mixed_assignment(value):
    return bool(re.search(r"\s+or\s+|\b(?:pooled|mixed)\s+(?:groups|conditions|treatments)\b", value, re.I))


def _biosample_sample_design_values(metadata):
    """Prefer an explicit sample time. Keep age, stage and exposure distinct."""
    treatments = _sample_attribute_values(metadata, _TREATMENT_KEYS)
    treatment = treatments[0] if len(treatments) == 1 else ""
    phase = treatment if re.fullmatch(
        r"(?i:pre)[- ](?:(?i:treatment|dose|infusion|injection)|[A-Z]{2,}[A-Za-z0-9-]*)", treatment
    ) else ""
    if (phase or _mixed_assignment(treatment)
            or re.fullmatch(r"(?:none(?: \(parental control\))?|mock untreated|unexposed|no|nil|ctrl|"
                            r"untreated(?: cells?| control)?|no treatment(?: \(control\))?|"
                            r"(?:parental |healthy |vehicle )?control(?: \d+)?|unsorted|sorted|"
                            r".+ staining and (?:FACS )?sorting|.+ na[iï]ve)", treatment, re.I)
            or (re.search(r"\bcontrol\b", treatment, re.I) and ";" not in treatment)):
        treatment = ""
    if not treatments:
        diet = _sample_attribute_values(metadata, {"diet"})
        injury = _sample_attribute_values(metadata, {"injury"})
        if len(diet) == len(injury) == 1:
            treatment = f"{diet[0]} diet and {injury[0]}"
    times = _sample_attribute_values(metadata, _TIME_KEYS)
    if len(times) > 1:
        return treatment, ""
    time_point = times[0] if times and not _mixed_assignment(times[0]) else ""
    if times:
        return treatment, time_point
    if phase:
        return treatment, phase
    clocks = _sample_attribute_values(metadata, {"zeitgeber time", "zeitgeber time (zt)", "zt"})
    if len(clocks) == 1 and re.fullmatch(r"\d+(?:\.\d+)?", clocks[0]):
        return treatment, "ZT" + clocks[0]
    days = _sample_attribute_values(metadata, {"days in vitro"})
    if len(days) == 1 and re.fullmatch(r"\d+(?:\.\d+)?", days[0]):
        time_point = days[0] + " days in vitro"
    injection = _sample_attribute_values(metadata, {"pre or post injection"})
    if not time_point and len(injection) == 1 and injection[0].lower() in {"pre", "post"}:
        time_point = injection[0].lower() + "-injection"
    title = _clean(getattr(_get_experiment(metadata), "title", ""))
    if not time_point and treatment:
        durations = re.findall(r"(?<![\w.])\d+(?:\.\d+)?\s*(?:hours?|hrs?|h|minutes?|min)(?![a-z0-9])", treatment, re.I)
        if len(set(durations)) == 1:
            time_point = durations[0]
    if not time_point and not re.search(r"\b(?:ligation|incubation|digestion|fixation|crosslinking)\b", title, re.I):
        hits = re.findall(r"(?<![A-Za-z0-9])(?:\d+(?:\.\d+)?\s*(?:hours?|hrs?|h|minutes?|min)|"
                          r"(?:day|week)\s+\d+(?:\.\d+)?)(?![A-Za-z0-9])", title, re.I)
        if len(set(hits)) == 1:
            time_point = hits[0]
    if not time_point:
        # A stage is useful timing context only when the sample title
        # independently identifies the same stage. Keep the context explicit.
        stages = _sample_attribute_values(metadata, {"developmental stage","dev stage","age"})
        named = [v for v in stages if re.fullmatch(r"(?:E|P)\d+(?:\.\d+)?",v,re.I)
                 and re.search(r"(?<![a-z0-9])"+re.escape(v)+r"(?![a-z0-9])",title,re.I)]
        if len(named) == 1:
            time_point = named[0]
    return treatment, time_point


def _biosample_design_annotations(metadata):
    """
    Collect explicitly deposited experimental-design attributes
    from structured BioSample metadata.

    These values are observational evidence only. They are not used
    here to infer study-level treatment/control groups, contrasts,
    time-course structure, or statistical design formulas.
    """

    sample = _get_sample(metadata)

    if sample is None:
        return []

    attributes = getattr(
        sample,
        "attributes",
        [],
    )

    annotations = []

    recognized_names = {
        "condition": "Condition",
        "experimental condition": "Experimental condition",
        "experimental_condition": "Experimental condition",
        "treatment": "Treatment",
        "control": "Control",
        "time": "Time",
        "timepoint": "Time point",
        "time point": "Time point",
        "time_point": "Time point",
    }

    for attribute in attributes:
        names = [
            getattr(attribute, "name", ""),
            getattr(attribute, "harmonized_name", ""),
            getattr(attribute, "display_name", ""),
        ]

        normalized_names = {
            str(name).strip().lower()
            for name in names
            if name
        }

        label = ""

        for name, candidate_label in recognized_names.items():
            if name in normalized_names:
                label = candidate_label
                break

        if not label:
            continue

        value = _clean(
            getattr(
                attribute,
                "value",
                "",
            )
        )

        if not value:
            continue

        annotation = (
            "BioSample structured metadata explicitly reports "
            f"{label.lower()}: {value}"
        )

        _append_unique(
            annotations,
            annotation,
        )

    return annotations


def _sample_attribute_values(metadata, keys):
    """Collect distinct non-placeholder values for explicit sample attributes."""
    values = []
    for attribute in getattr(_get_sample(metadata), "attributes", []) or []:
        names = {str(getattr(attribute, k, "") or "").strip().lower().replace("_", " ")
                 for k in ("name", "display_name", "harmonized_name")}
        value = _clean(getattr(attribute, "value", ""))
        if names & keys and value and value.lower() not in {"unknown", "not collected", "not provided", "not applicable", "not specified", "none", "n/a", "n.a.", "na", "missing"} and not value.lower().startswith("missing:"):
            if value not in values:
                values.append(value)
    return values


def _design_sample(metadata):
    """Read one verified GSM's explicit labels if BioSample attributes are absent.

    Never mix two attribute sets or write GEO values back to the SRA record.
    """
    from copy import copy
    from rnaseq_nav.intelligence.library_evidence import verified_samples
    from rnaseq_nav.models import SampleAttribute

    sample = getattr(metadata, "sample", None)
    if sample is None or getattr(sample, "attributes", None):
        return metadata, ""
    allowed = {getattr(getattr(metadata, k, None), "accession", "") for k in ("experiment", "run")}
    links = {item.get("sample_accession") for item in verified_samples(metadata)
             if item.get("linked_sra_accession") and item["linked_sra_accession"] in allowed}
    if len(links) != 1:
        return metadata, ""
    gsm, = links
    if not re.fullmatch(r"GSM\d+", str(gsm)):
        return metadata, ""
    raw = (getattr(metadata, "source_records", None) or {}).get(gsm, {})
    if not isinstance(raw, dict) or raw.get("Sample_geo_accession") != [gsm]:
        return metadata, ""
    relations = " ".join(raw.get("Sample_relation", []))
    if not any(key and re.search(rf"\b{re.escape(key)}\b", relations) for key in allowed):
        return metadata, ""
    biosample = getattr(sample, "biosample", "")
    linked = set(re.findall(r"\bSAM[NED][A-Z]*\d+\b", relations))
    if biosample and linked and linked != {biosample}:
        return metadata, ""
    values = []
    for line in raw.get("Sample_characteristics_ch1", []):
        key, sep, value = line.partition(":")
        if sep and key.strip() and value.strip():
            values.append(SampleAttribute(name=key.strip(), value=value.strip()))
    if not values:
        return metadata, ""
    context = copy(metadata)
    context.sample = copy(sample)
    context.sample.attributes = values
    return context, gsm


def _sample_design_labels(metadata):
    """Recover accession-scoped labels; keep study-wide assignments separate."""
    condition = ""
    control = ""
    replicate = ""
    title = _clean(getattr(_get_experiment(metadata), "title", ""))
    # Prefer a deposited group or phenotype. If the title identifies a genotype,
    # preserve that identity separately from an intervention on the same sample.
    for keys in (_GROUP_KEYS, {"disease state", "disease status", "disease"}, {"injury"}, {"phenotype", "response", "response status"}):
        values = _sample_attribute_values(metadata, keys)
        if "phenotype" in keys:
            # A species name sometimes occupies the phenotype column.
            species = {"mouse", "human", "rat", "mus musculus", "homo sapiens"}
            species.update(x.casefold() for x in _sample_attribute_values(metadata, {"scientific name", "common name", "organism"}))
            values = [v for v in values if v.casefold() not in species]
        if values:
            condition = values[0] if len(values) == 1 and not _mixed_assignment(values[0]) else ""
            break
    else:
        genotypes = _sample_attribute_values(metadata, {"genotype"})
        interventions = _sample_attribute_values(metadata, _TREATMENT_KEYS)
        # A genotype repeated in the title is a stronger group cue than
        # a reagent. Preserve the unmodified treatment in its own column.
        if len(genotypes) == 1:
            allele = re.search(r"\[([^\[\]\s]+\([^)]+\))(?:\s+[IVX]+)?\]", genotypes[0])
            if allele and allele[1].casefold() in title.casefold():
                condition = allele[1]
            elif re.search(r"\bfl/fl\b", genotypes[0], re.I) and re.search(r"\bfloxed(?=\W|_|$)", title, re.I):
                condition = genotypes[0]
            elif re.search(r"(?:knockdown|knockout)$", genotypes[0], re.I):
                short = re.sub("knockdown$", "KD", genotypes[0], flags=re.I)
                short = re.sub("knockout$", "KO", short, flags=re.I)
                if short.casefold() in title.casefold():
                    condition = genotypes[0]
            elif "::" in genotypes[0]:
                segment = genotypes[0].split("::")[-1]
                stem = re.sub(r"\s+(?:overexpression|knockdown|knockout)$","",segment,flags=re.I)
                if stem and re.search(re.escape(stem).replace(r"\ ",r"[._ -]+"),title,re.I):
                    condition = segment
        if len(genotypes) == 1 and not interventions and not condition:
            condition = genotypes[0]
        for keys in ({"genotype"}, {"ecotype"}, {"dev stage", "developmental stage"}):
            if condition:
                break
            values = _sample_attribute_values(metadata, keys)
            if len(values) == 1:
                token = re.escape(values[0]).replace(r"\-", "[-_ ]?").replace(r"\ ", "[-_ ]+")
                if re.search(r"(?<![A-Za-z0-9])"+token+r"(?=$|[^A-Za-z]|\d)", title, re.I):
                    condition = values[0]
                    break
        lines = _sample_attribute_values(metadata, {"cell line"})
        if not condition and len(lines) == 1:
            # Retain a line explicitly used as the title's group label.
            # A recognizable engineered line can also be abbreviated there.
            line = lines[0]
            stem = line.split("-")[0]
            if re.search(r"(?:^|:\s*)"+re.escape(line)+r"_(?=[A-Za-z])",title,re.I):
                condition = line
            elif "-" in line and len(stem) >= 5 and re.search(r"(?<!\w)"+re.escape(stem)+r"_",title,re.I):
                condition = line
        if not condition:
            for keys in (_TREATMENT_KEYS, {"genotype"}):
                values = _sample_attribute_values(metadata, keys)
                if values:
                    condition = values[0] if len(values) == 1 and not _mixed_assignment(values[0]) else ""
                    break
        if not condition and not interventions and not genotypes:
            varieties = _sample_attribute_values(metadata, {"variety", "cultivar"})
            if len(varieties) == 1:
                condition = varieties[0]
            lines = _sample_attribute_values(metadata, {"cell line"})
            if not condition and len(lines) == 1 and lines[0].casefold() in title.casefold():
                condition = lines[0]
            if not condition and len(lines) == 1 and re.search(r"\b(?:neg|pos)\.?\s+sort\b",lines[0],re.I):
                condition = lines[0]
        if not condition and not interventions and not genotypes:
            cohorts = _sample_attribute_values(metadata, {"cohort"})
            studies = _sample_attribute_values(metadata, {"experiment"})
            strains = _sample_attribute_values(metadata, {"strain"})
            accessions = _sample_attribute_values(metadata, {"accession"})
            if len(cohorts) == 1:
                condition = (studies[0] + " cohort " if len(studies) == 1 else "") + cohorts[0]
            elif len(accessions) == 1 and re.search(r"\bacc(?:ession)?[. _:-]+" + re.escape(accessions[0]) + r"\b", title, re.I):
                condition = "accession " + accessions[0]
            elif len(strains) == 1:
                stem = re.split(r"[-_/]|(?<=[A-Za-z])(?=\d)", strains[0])[0]
                if strains[0].lower() not in {"mouse","human","rat","wild type","unknown"} and (strains[0].casefold() in title.casefold() or (len(stem) >= 4 and re.search(r"\b"+re.escape(stem)+r"\b",title,re.I))):
                    condition = strains[0]
        # A named fraction can distinguish samples sharing the same cell line.
        marker = re.search(r"(?:^|,\s*)([A-Za-z][\w-]*\s+(?:pos|neg|positive|negative))(?=\s*[,;]|$)",title,re.I)
        if marker and not interventions:
            condition = marker[1]
        # A source description may confirm a diagnosis appearing verbatim
        # in the title after a local specimen identifier.
        sources = _sample_attribute_values(metadata, {"source name", "source name ch1"})
        diagnosis = re.fullmatch(r"[A-Za-z]*\d+\s+(.{4,100})",title)
        if diagnosis and any(("with "+diagnosis[1]).casefold() in v.casefold() for v in sources):
            condition = diagnosis[1]
        # Recognize a named sorted population or a factor-specific condition.
        fractions = _sample_attribute_values(metadata, {"cell type"})
        if len(fractions)==1 and re.search(r"\bfraction$",fractions[0],re.I) and fractions[0][:-9].lower() in title.lower():
            condition = fractions[0]
        named_keys = {str(getattr(a,"name","")).strip().lower().replace("_"," ")
                      for a in getattr(_get_sample(metadata),"attributes",[]) or []
                      if str(getattr(a,"name","")).lower().replace("_"," ").endswith(" condition")}
        named_values = _sample_attribute_values(metadata,named_keys)
        if len(named_values)==1:
            condition=named_values[0]
        # Prefer a compact title label when it independently names the
        # same intervention. Do not discard dose or timing from treatment.
        dose = re.fullmatch(r"[\d.]+\s*(?:mg|ug|µg|g)/kg\s+([\w-]+)\s*[-,]\s*day\s*\d+",condition,re.I)
        if dose and re.search(r"(?<![a-z0-9])"+re.escape(dose[1])+r"(?![a-z0-9])", title,re.I):
            condition = dose[1]
        condition = re.sub(r"(\bcontrol)\s+\d+$",r"\1",condition,flags=re.I)
    injection = _sample_attribute_values(metadata, {"pre or post injection"})
    if len(injection) == 1 and injection[0].lower() in {"pre", "post"}:
        if condition in _sample_attribute_values(metadata, {"treatment"}):
            condition = injection[0].lower() + "-injection"

    roles = _sample_attribute_values(metadata, _GROUP_KEYS | {"sample role", "treatment", "genotype", "disease state", "control", "control status"})
    if not condition and not _sample_attribute_values(metadata, _GROUP_KEYS | _TREATMENT_KEYS):
        if re.search(r"(?:^|:\s*)\d*\s*(control|ctrl)(?:\s*\d+)?(?:;|,|$)",title,re.I):
            condition = "Control"
    if re.search(r"(?:^|[\s,;:_-])(?:healthy |untreated |vehicle )?control(?:$|[\s,;:_-]|\d)",title,re.I) and not re.search(r"\b(?:quality|positive|negative|input|no|non)[ -]control\b|\bcontrol\s+(?:antibody|region|gene|probe)\b",title,re.I):
        control = "control"
    for role in roles:
        if re.fullmatch(r"sham[- ]operated", role, re.I):
            control = "sham-operated"
            break
        if re.fullmatch(r"(?:healthy control(?: .*)?|control|ctrl|no treatment\s*\(control\)|euthermic control(?:\s+\d+)?)", role, re.I):
            control = "control"

    if re.fullmatch(r"no treatment\s*\(control\)", condition, re.I):
        condition = "Control"
    role_labels = _sample_attribute_values(metadata, {"replicate", "replication"})
    if len(role_labels) == 1 and re.match(r"^control[-_]", role_labels[0], re.I):
        control = control or "control"
        condition = condition or "Control"

    for keys, prefix in (({"biological replicate"}, "Biological"), ({"technical replicate"}, "Technical"),
                         ({"replicate", "replication", "replicate number"}, "")):
        values = _sample_attribute_values(metadata, keys)
        if not values:
            continue
        if len(values) == 1:
            value = values[0]
            number = re.search(r"(?:^|[-_\s])(?:rep(?:licate|lication)?[._ -]*)?(\d+)$", value, re.I)
            # A numeric suffix on an opaque label is not itself a replicate number.
            if number and (value.isdigit() or re.search(r"rep(?:licate|lication)?[._ -]*\d+$", value, re.I)):
                replicate = (f"{prefix} replicate {number[1]}" if prefix
                             else f"Replicate {number[1]}; type unspecified")
            elif not prefix:
                replicate = f"Replicate label {value}; type unspecified"
            else:
                replicate = f"{prefix} replicate {value}"
        break
    if not replicate and not _sample_attribute_values(metadata, {"biological replicate", "technical replicate", "replicate", "replication", "replicate number"}):
        for text in [title, *_sample_attribute_values(metadata, {"source name"})]:
            typed = re.search(r"(?:^|[\s,;:_-])(biol(?:ogical)?|tech(?:nical)?)\.?[ _-]+rep(?:licate)?[ ._-]*(\d+)\b", text, re.I)
            if typed:
                kind = "Biological" if typed[1].lower().startswith("biol") else "Technical"
                replicate = f"{kind} replicate {typed[2]}"
                break
    if not replicate and not role_labels and not _sample_attribute_values(metadata, {"biological replicate", "technical replicate", "replicate number"}):
        identifiers = re.findall(r"(?:^|[\s,;:_(.-])rep(?:licate|l)?[ ._#-]*(\d+)(?![a-z0-9])", title, re.I)
        if len(set(identifiers)) == 1:
            replicate = f"Replicate {identifiers[0]}; type unspecified"
    # Never promote a mixed group, a negated role or conflicting replicate
    # identifiers to a single definite assignment.
    groups = _sample_attribute_values(metadata, _GROUP_KEYS)
    if len(groups) > 1 or any(_mixed_assignment(v) for v in groups):
        condition = control = ""
    flags = _sample_attribute_values(metadata, {"control", "control status", "is control"})
    if any(re.fullmatch(r"no|false|not control|non[- ]control|0", v, re.I) for v in flags):
        control = ""
    ids = re.findall(r"(?:^|[\s,;:_(.-])rep(?:licate|l)?[ ._#-]*(\d+)(?![a-z0-9])", title, re.I)
    if len(set(ids)) > 1:
        replicate = ""
    return condition, control, replicate


def _biosample_replicate_annotation(metadata):
    """
    Detect an explicitly deposited biological-replicate annotation
    from structured BioSample attributes.

    This is observational evidence only. It does not establish the
    complete study-level replicate structure.
    """

    sample = getattr(
        metadata,
        "sample",
        None,
    )

    if sample is None:
        return ""

    attributes = getattr(
        sample,
        "attributes",
        [],
    )

    for attribute in attributes:

        names = [
            getattr(
                attribute,
                "name",
                "",
            ),
            getattr(
                attribute,
                "harmonized_name",
                "",
            ),
            getattr(
                attribute,
                "display_name",
                "",
            ),
        ]

        normalized_names = {
            str(name).strip().lower()
            for name in names
            if name
        }

        value = str(
            getattr(
                attribute,
                "value",
                "",
            )
        ).strip()

        normalized_value = value.lower()

        name_is_biological = any(
            name in {
                "biological replicate",
                "biological_replicate",
                "biological-replicate",
            }
            for name in normalized_names
        )

        name_is_generic_replicate = any(
            name in {
                "replicate",
                "replicate number",
                "replicate_number",
            }
            for name in normalized_names
        )

        value_is_biological = bool(
            re.search(
                r"\bbiological\s+replicate\b",
                normalized_value,
                flags=re.IGNORECASE,
            )
        )

        if not (
            name_is_biological
            or (
                name_is_generic_replicate
                and value_is_biological
            )
        ):
            continue

        if value:
            return (
                f"Biological replicate annotation '{value}' "
                "is explicitly reported in the BioSample metadata. "
                "This provides partial replicate evidence; complete "
                "sample-level replicate structure is not established "
                "from the inspected accession alone."
            )

        return (
            "A biological replicate annotation is explicitly "
            "reported in the BioSample metadata; the replicate "
            "identifier/value is not specified."
        )

    return ""


def _assess_replicates(metadata):
    """
    Assess explicit replicate information.

    Priority:

    1. Construction protocol
    2. Experiment title
    3. Structured BioSample biological-replicate annotation
    4. Run metadata

    A sequencing run is never interpreted as a biological replicate.

    BioSample replicate annotations are treated as partial evidence
    unless the available metadata establishes the complete sample-level
    replicate structure.
    """

    experiment = _get_experiment(metadata)

    title = _clean(getattr(experiment, "title", ""))
    protocol = _protocol(metadata)

    # ------------------------------------------------------
    # Protocol: explicit biological replicates
    # ------------------------------------------------------

    if protocol:

        if re.search(r"\bpooled\s+(?:as|into)\s+(?:one|a single)\s+biological replicate\b", protocol, re.I):
            return "One pooled biological replicate per sample"

        patterns = [
            r"\b(\d+)\s+biological\s+replicates?\b",
            r"\bthree\s+biological\s+replicates?\b",
            r"\btwo\s+biological\s+replicates?\b",
            r"\bfour\s+biological\s+replicates?\b",
            r"\bfive\s+biological\s+replicates?\b",
        ]

        for pattern in patterns:

            match = re.search(
                pattern,
                protocol,
                flags=re.IGNORECASE,
            )

            if match:

                phrase = match.group(0).strip()

                number_map = {
                    "two": "2",
                    "three": "3",
                    "four": "4",
                    "five": "5",
                }

                for word, number in number_map.items():

                    phrase = re.sub(
                        rf"\b{word}\b",
                        number,
                        phrase,
                        flags=re.IGNORECASE,
                    )

                return (
                    phrase.capitalize()
                    + " are explicitly documented in the "
                    "library construction protocol."
                )

        if re.search(
            r"\bbiological\s+replicate\b",
            protocol,
            flags=re.IGNORECASE,
        ):
            return (
                "Biological replicate information is explicitly "
                "documented in the library construction protocol."
            )

    # ------------------------------------------------------
    # Title: explicit biological replicate
    # ------------------------------------------------------

    biosample_replicate = _biosample_replicate_annotation(metadata)

    if title:

        # Token boundaries accommodate submitter separators, including underscores.
        compact = re.search(
            r"(?:^|[.\s_,;:-])(?:(biological|technical)[ _-]+)?"
            r"rep(?:licate)?[._ -]*(\d+)(?=$|[\s_,;:-])", title, re.I
        )
        if compact:
            kind, label = compact.groups()
            if kind:
                if kind.lower() == "technical":
                    return f"Technical replicate {label}; biological replicate status is not established."
                return f"Biological replicate {label} is explicitly identified in the experiment title."
            return biosample_replicate or f"Replicate {label}; type unspecified"

        match = re.search(
            r"\bbiological\s+replicate\s+([A-Za-z0-9_-]+)",
            title,
            flags=re.IGNORECASE,
        )

        if match:

            return (
                f"Biological replicate {match.group(1)} is explicitly "
                "identified in the experiment title."
            )

        match = re.search(
            r"\breplicate\s+([A-Za-z0-9_-]+)",
            title,
            flags=re.IGNORECASE,
        )

        if match:

            return (
                f"Replicate {match.group(1)} is explicitly identified "
                "in the experiment title; biological or technical "
                "replicate status is not established."
            )

    # ------------------------------------------------------
    # BioSample: structured biological replicate annotation
    # ------------------------------------------------------

    if biosample_replicate:
        return biosample_replicate
    labels = _sample_attribute_values(metadata, {"replicate", "replication", "replicate number"})
    if len(labels) == 1:
        identifier = labels[0]
        number = re.fullmatch(r"(?:rep(?:licate|lication)?[ ._:-]*)?(\d+)", identifier, re.I)
        if number:
            return f"Replicate {number.group(1)}; type unspecified"
        return f"Replicate label {identifier}; type unspecified"

    # Replication is meaningful for every assay. A run identifier alone
    # leaves biological replication unresolved regardless of library strategy.
    # ------------------------------------------------------
    # Run metadata
    # ------------------------------------------------------

    run = getattr(
        metadata,
        "run",
        None,
    )

    run_accession = ""

    if run is not None:
        run_accession = _clean(
            getattr(
                run,
                "accession",
                "",
            )
        )

    if run_accession:
        return (
            "One sequencing run is represented by the inspected "
            "accession; biological replicate status is not "
            "established by this information alone."
        )

    return (
        "Replicate structure could not be established from the "
        "available metadata."
    )


def _has_complex_design(metadata):
    """
    Identify protocol language indicating a multifactorial or
    sequential experimental design.

    This does not determine the experimental groups. It only prevents
    Scout from assigning the strongest confidence level when the
    available evidence indicates that the design is more complex than
    a simple single-factor treatment/control experiment.
    """

    protocol = _protocol(metadata)

    if not protocol:
        return False

    complexity_patterns = [
        r"\bfirst\s+stressor\b",
        r"\bsecond\s+stressor\b",
        r"\bmultiple\s+(?:stressors?|treatments?|pathogens?)\b",
        r"\bcombination\s+of\s+[^.\n]*pathogens?\b",
        r"\b(?:above|below)[-\s]ground\s+pathogens?\b",
        r"\bmock\s+treatment\b",
    ]

    for pattern in complexity_patterns:

        if re.search(
            pattern,
            protocol,
            flags=re.IGNORECASE,
        ):
            return True

    return False


# ==========================================================
# Design description
# ==========================================================

def _build_design_description(
    condition,
    control,
    treatment,
    time_point,
    replicate_information,
):
    """
    Build a conservative natural-language description.
    """

    established = []

    if condition:
        established.append("experimental context")

    if control:
        established.append("control information")

    if treatment:
        established.append("treatment information")

    if time_point:
        established.append("time-point information")

    if (
        replicate_information
        and "could not be established"
        not in replicate_information.lower()
        and "not established"
        not in replicate_information.lower()
        and "type unspecified" not in replicate_information.lower()
        and "one pooled biological replicate" not in replicate_information.lower()
    ):
        established.append("replicate information")

    if (
        condition
        and control
        and treatment
        and replicate_information
        and "could not be established"
        not in replicate_information.lower()
        and "not established"
        not in replicate_information.lower()
        and "type unspecified" not in replicate_information.lower()
        and "one pooled biological replicate" not in replicate_information.lower()
    ):
        return (
            "The available metadata explicitly document key elements "
            "of the experimental design, including experimental "
            "context, treatment/control information, and replicate "
            "structure."
        )

    if established:

        return (
            "The available metadata contain explicit experimental "
            "design information, but the complete experimental group "
            "structure cannot be established from the inspected "
            "accession alone."
        )

    return (
        "The available metadata do not provide enough information "
        "to establish the experimental design."
    )


# ==========================================================
# Main Layer 2 Function
# ==========================================================

def _add_study_biosample_patterns(insight, evidence):
    """Summarize explicit treatment/time attributes across BioSamples.

    These summaries are observed metadata patterns, not assignments
    of study-level groups or biological replicate structure.
    """
    if evidence is None:
        return

    retrieved = getattr(evidence, "retrieved_biosample_count", 0)
    unique = getattr(evidence, "unique_biosample_count", 0)

    _append_unique(
        insight.observed_features,
        f"Study BioSample metadata retrieved for {retrieved} of "
        f"{unique} unique BioSamples.",
    )

    attribute_values = getattr(evidence, "attribute_values", {}) or {}

    treatment_keys = {
        "treatment",
        "treatments",
        "experimental treatment",
        "experimental_treatment",
        "treatment group",
        "treatment_group",
    }
    time_keys = {
        "time",
        "time point",
        "time_point",
        "timepoint",
        "sampling time",
        "sampling_time",
        "collection time",
        "collection_time",
    }

    def normalize_key(value):
        return " ".join(
            str(value).strip().lower().replace("-", " ").split()
        )

    def summarize(keys, label):
        matched = []
        for key, values in attribute_values.items():
            normalized_key = normalize_key(key)
            normalized_key_underscore = normalized_key.replace(" ", "_")
            if (
                normalized_key not in keys
                and normalized_key_underscore not in keys
            ):
                continue

            if not isinstance(values, dict):
                continue

            entries = [
                (str(value).strip(), count)
                for value, count in values.items()
                if str(value).strip() and isinstance(count, int) and count > 0
            ]
            if entries:
                entries.sort(key=lambda item: item[0].lower())
                pattern = ", ".join(
                    f"{value} ({count} BioSample{'s' if count != 1 else ''})"
                    for value, count in entries
                )
                matched.append(f"{key}: {pattern}")

        if matched:
            _append_unique(
                insight.observed_features,
                f"Observed study BioSample {label} patterns — "
                + "; ".join(matched)
                + ". Counts represent BioSample records, not confirmed "
                  "independent biological replicates.",
            )

    summarize(treatment_keys, "treatment")
    summarize(time_keys, "time-point")

    for warning in getattr(evidence, "warnings", []) or []:
        if warning:
            _append_unique(
                insight.warnings,
                f"Study BioSample enrichment: {warning}",
            )


def generate_design_insight(metadata, study_biosample_evidence=None, *, reported_groups=None):
    """
    Generate an evidence-based experimental design interpretation.

    Construction protocol information is treated as observed evidence
    when it explicitly documents a design feature.
    """

    insight = ExperimentalDesignInsight()
    original_metadata = metadata
    metadata, linked_gsm = _design_sample(metadata)
    if linked_gsm:
        insight.observed_features.append(
            f"BioSample attributes unavailable. Sample labels use characteristics from verified GEO sample {linked_gsm}."
        )

    (
        insight.sample_treatment,
        insight.sample_time_point,
    ) = _biosample_sample_design_values(metadata)

    (insight.sample_condition, insight.sample_control,
     insight.sample_replicate_status) = _sample_design_labels(metadata)

    for label, keys in (("condition", _GROUP_KEYS), ("treatment", _TREATMENT_KEYS), ("time", _TIME_KEYS)):
        values = _sample_attribute_values(metadata, keys)
        if len(values) > 1 or any(_mixed_assignment(v) for v in values):
            _append_unique(insight.warnings, f"Multiple or ambiguous sample {label} values. Review the deposited attributes.")
    if insight.sample_time_point:
        if _sample_attribute_values(metadata, _TIME_KEYS | {"days in vitro", "pre or post injection"}):
            insight.sample_time_context = "Reported sample timing. Check the event before comparison."
        elif re.fullmatch(r"(?:E|P)\d+(?:\.\d+)?", insight.sample_time_point, re.I):
            insight.sample_time_context = "Developmental stage in title and sample metadata, not elapsed time."
        elif insight.sample_time_point.startswith("ZT"):
            insight.sample_time_context = "Reported zeitgeber time."
        elif insight.sample_time_point.lower().startswith("pre"):
            insight.sample_time_context = "Reported pre-intervention phase."
        elif insight.sample_time_point in insight.sample_treatment:
            insight.sample_time_context = "Exposure duration only. Collection time is unconfirmed."
        else:
            insight.sample_time_context = "Interval in the sample title. Collection time is unconfirmed."
    ages = _sample_attribute_values(metadata, {"age", "age at collection"})
    stages = _sample_attribute_values(metadata, {"dev stage", "developmental stage"})
    if len(ages) == 1:
        insight.sample_age = ages[0]
    if len(stages) == 1:
        insight.sample_developmental_stage = stages[0]

    metadata = original_metadata
    _add_study_biosample_patterns(
        insight,
        study_biosample_evidence,
    )

    observed = _collect_observed_metadata(
        metadata
    )

    title = observed.get(
        "title",
        "",
    )

    protocol = observed.get(
        "construction_protocol",
        "",
    )

    # ------------------------------------------------------
    # Record basic observed metadata
    # ------------------------------------------------------

    if title:

        _append_unique(
            insight.observed_features,
            f"Experiment title: {title}",
        )

    if observed.get("library_strategy"):

        _append_unique(
            insight.observed_features,
            "Library strategy: "
            + observed["library_strategy"],
        )

    if observed.get("layout"):

        _append_unique(
            insight.observed_features,
            "Sequencing layout: "
            + observed["layout"],
        )

    if observed.get("platform"):

        _append_unique(
            insight.observed_features,
            "Sequencing platform: "
            + observed["platform"],
        )

    if observed.get("organism"):

        _append_unique(
            insight.observed_features,
            "Organism: "
            + observed["organism"],
        )

    if protocol:

        _append_unique(
            insight.observed_features,
            "Library construction protocol is available as an "
            "experimental-design evidence source.",
        )

    # ------------------------------------------------------
    # Structured BioSample experimental-design evidence
    # ------------------------------------------------------

    biosample_design_annotations = _biosample_design_annotations(
        metadata
    )

    for annotation in biosample_design_annotations:

        _append_unique(
            insight.observed_features,
            annotation,
        )

    # ------------------------------------------------------
    # Condition
    # ------------------------------------------------------

    condition = _detect_condition(
        title,
        protocol,
    )

    control = _detect_control(title, protocol)
    treatment = _detect_treatment(title, protocol)
    if reported_groups and not _has_complex_design(metadata):
        # Keep independently inferred design cues if they disagree. A label
        # map by itself cannot establish the statistical design.
        if not (control or treatment or condition):
            insight.reported_groups = reported_groups
            condition = reported_groups["factor"]
            insight.condition = condition
            labels = ", ".join(f"{name} ({count})" for name, count in reported_groups["counts"].items())
            insight.observed_features.append(f"Sample {condition} labels by distinct identifier: {labels}.")

    if condition and not insight.reported_groups:

        insight.condition = condition

        # If the protocol independently supports the biological
        # context, record the resulting interpretation as observed
        # evidence rather than treating it as title-only inference.
        protocol_support = False

        if protocol:

            if condition.lower() == "pathogen infection":

                protocol_support = bool(
                    re.search(
                        r"\b(?:pathogen|pathogens)\b|"
                        r"\binfect(?:ed|ion|ious)?\b|"
                        r"\bstressor\b",
                        protocol,
                        flags=re.IGNORECASE,
                    )
                )

            else:

                protocol_support = bool(
                    re.search(
                        re.escape(condition),
                        protocol,
                        flags=re.IGNORECASE,
                    )
                )

        if protocol_support:

            _append_unique(
                insight.observed_features,
                "Experimental context explicitly supported by "
                "the library construction protocol: "
                + condition,
            )

        else:

            _append_unique(
                insight.inferred_features,
                "The experiment title suggests an experimental "
                "condition or context: "
                + condition
                + ".",
            )

    # ------------------------------------------------------
    # Control
    # ------------------------------------------------------

    if not control and observed.get("library_strategy") == "CHIP_SEQ":
        if re.search(r"(?:^|[ _,;:(-])input(?=$|[ _,;:)-])", title or "", re.I):
            control = "input control"

    if insight.reported_groups:
        control = insight.control = insight.reported_groups["control"]
    elif control:

        insight.control = control

        if protocol and re.search(
            r"\bmock\s+(?:treatment|control)\b|"
            r"\bvehicle\s+control\b|"
            r"\buntreated\s+(?:control|samples?|cells?|plants?)\b",
            protocol,
            flags=re.IGNORECASE,
        ):
            _append_unique(
                insight.observed_features,
                "Control information explicitly documented in the "
                "library construction protocol: "
                + control,
            )

        else:

            _append_unique(
                insight.observed_features,
                "Control terminology explicitly present in the "
                "experiment title: "
                + control,
            )

    else:

        _append_unique(
            insight.warnings,
            "No explicit control group was identified in the experiment title or library protocol. "
            "Review individual sample annotations for control labels.",
        )

        _append_unique(
            insight.missing_information,
            "Control-group annotation",
        )

    # ------------------------------------------------------
    # Treatment
    # ------------------------------------------------------

    if insight.reported_groups:
        treatment = insight.treatment = insight.reported_groups["treatment"]
    elif treatment:

        insight.treatment = treatment

        if protocol:

            _append_unique(
                insight.observed_features,
                "Treatment/intervention relationship explicitly "
                "documented in the library construction protocol: "
                + treatment,
            )

        else:

            _append_unique(
                insight.observed_features,
                "Treatment relationship explicitly present in the "
                "experiment title: "
                + treatment,
            )

    else:

        _append_unique(
            insight.warnings,
            "No unambiguous treatment assignment was identified "
            "from the available metadata.",
        )

        _append_unique(
            insight.missing_information,
            "Treatment-group annotation, if applicable",
        )

    # ------------------------------------------------------
    # Time point
    # ------------------------------------------------------

    time_point = _detect_time_point(
        title,
        protocol,
    )

    if time_point:

        insight.time_point = time_point

        if not _detect_time_point(title):

            _append_unique(
                insight.observed_features,
                "Sampling time information explicitly documented "
                "in the library construction protocol: "
                + time_point,
            )

        else:

            _append_unique(
                insight.observed_features,
                "Time-point information explicitly present in the "
                "experiment title: "
                + time_point,
            )

    else:

        _append_unique(
            insight.missing_information,
            "Time-point information, if applicable",
        )

    # ------------------------------------------------------
    # Replicates
    # ------------------------------------------------------

    insight.replicate_information = _assess_replicates(
        metadata
    )

    replicate_text = insight.replicate_information.lower()

    has_partial_replicate_evidence = (
        "partial replicate evidence" in replicate_text
    )

    replicate_structure_unresolved = (
        "could not be established" in replicate_text
        or "type unspecified" in replicate_text
        or "not established" in replicate_text
    )

    if has_partial_replicate_evidence:

        _append_unique(
            insight.observed_features,
            "Partial biological replicate evidence explicitly "
            "documented in available BioSample metadata; complete "
            "sample-level replicate structure remains unresolved.",
        )

    elif not replicate_structure_unresolved:

        if protocol and "protocol" in replicate_text:

            _append_unique(
                insight.observed_features,
                "Biological replicate information explicitly "
                "documented in the library construction protocol.",
            )

        else:

            _append_unique(
                insight.observed_features,
                "Replicate information explicitly documented in "
                "available metadata.",
            )

    else:

        _append_unique(
            insight.missing_information,
            "Biological replicate annotation",
        )

    # ------------------------------------------------------
    # Conservative warning
    # ------------------------------------------------------

    if _has_complex_design(metadata):

        _append_unique(
            insight.warnings,
            "The available protocol indicates a multifactorial or "
            "sequential experimental design; complete sample-level "
            "group assignments are not established by this accession "
            "alone.",
        )

    if (
        condition
        or control
        or treatment
        or time_point
    ):

        _append_unique(
            insight.warnings,
            "Experimental relationships are interpreted from "
            "explicitly documented metadata; sample-level group "
            "assignments should be confirmed before downstream "
            "statistical analysis.",
        )

    # ------------------------------------------------------
    # Design confidence
    # ------------------------------------------------------

    established_count = 0

    if condition:
        established_count += 1

    if control:
        established_count += 1

    if treatment:
        established_count += 1

    if time_point:
        established_count += 1

    if (
        insight.replicate_information
        and "could not be established"
        not in insight.replicate_information.lower()
        and "not established"
        not in insight.replicate_information.lower()
        and "type unspecified" not in insight.replicate_information.lower()
        and "one pooled biological replicate" not in insight.replicate_information.lower()
    ):
        established_count += 1

    if protocol:

        # Rich protocol evidence is not equivalent to a completely
        # resolved sample-level experimental design. In particular,
        # unresolved treatment/control relationships should prevent
        # the strongest confidence label.

        complete_group_structure = (
            bool(treatment)
            and bool(control)
            and (
                insight.replicate_information
                and "could not be established"
                not in insight.replicate_information.lower()
                and "not established"
                not in insight.replicate_information.lower()
                and "type unspecified" not in insight.replicate_information.lower()
                and "one pooled biological replicate" not in insight.replicate_information.lower()
            )
        )

        complex_design = _has_complex_design(metadata)

        # A multifactorial/sequential protocol can contain strong
        # evidence while still lacking sample-level group mapping.
        # Do not call such a design "Well characterized" merely
        # because several metadata fields were detected.
        if (
            established_count >= 4
            and complete_group_structure
            and not complex_design
        ):

            insight.design_confidence = (
                "Well characterized"
            )

        elif established_count >= 3:

            insight.design_confidence = (
                "Substantially characterized"
            )

        elif established_count >= 2:

            insight.design_confidence = (
                "Partially characterized"
            )

        elif (
            insight.sample_treatment
            and insight.sample_time_point
            and "unconfirmed" not in insight.sample_time_context.lower()
        ):

            # Sample-level annotations support partial evidence only.
            # They do not establish study-level group assignments.
            insight.design_confidence = (
                "Partially characterized"
            )

        else:

            insight.design_confidence = (
                "Insufficient information"
            )

    else:

        if established_count >= 3:

            insight.design_confidence = (
                "Substantially characterized"
            )

        elif established_count >= 2:

            insight.design_confidence = (
                "Partially characterized"
            )

        elif (
            insight.sample_treatment
            and insight.sample_time_point
            and "unconfirmed" not in insight.sample_time_context.lower()
        ):

            # Explicit sample-level annotations support partial
            # evidence, but do not establish study-level assignments.
            insight.design_confidence = (
                "Partially characterized"
            )

        else:

            insight.design_confidence = (
                "Insufficient information"
            )

    # ------------------------------------------------------
    # Description
    # ------------------------------------------------------

    insight.design_description = _build_design_description(
        condition,
        control,
        treatment,
        time_point,
        insight.replicate_information,
    )
    if insight.reported_groups:
        insight.design_confidence = "Partially characterized"
        insight.design_description = (
            f"The deposited {condition} field identifies {labels}. Counts refer to distinct sample IDs. "
            "Confirm independent biological units, pooling and any pairing before comparing groups."
        )

    # Explain the confidence decision without promoting sample-level
    # annotations into study-level assignments.
    if insight.design_confidence == "Well characterized":
        explanation = (
            "Multiple study-level design features are established, "
            "including treatment/control structure and replicate "
            "information. Confirm group assignments before analysis."
        )
    elif insight.design_confidence == "Substantially characterized":
        explanation = (
            "Several study-level design features are established, "
            "but some aspects of the experimental structure remain "
            "unresolved."
        )
    elif insight.design_confidence == "Partially characterized":
        explanation = (
            "Some design evidence is available, but the complete "
            "study-level experimental structure is not established."
        )
    else:
        explanation = (
            "Available metadata does not establish enough of the "
            "study-level experimental design for a stronger "
            "confidence assessment."
        )

    sample_evidence = []
    if insight.sample_condition:
        sample_evidence.append(f"Sample condition candidate: {insight.sample_condition}")
    if insight.sample_treatment:
        sample_evidence.append(
            f"BioSample treatment observed: {insight.sample_treatment}"
        )
    if insight.sample_time_point:
        sample_evidence.append(
            f"Sample timing: {insight.sample_time_point}. {insight.sample_time_context}"
        )

    if sample_evidence:
        explanation += (
            " Sample-level evidence: "
            + "; ".join(sample_evidence)
            + ". These observations do not independently establish "
              "study-level treatment groups or the complete design."
        )

    unresolved = []
    if not control:
        unresolved.append("control/group structure")
    if not treatment:
        unresolved.append("study-level treatment assignment")
    if not time_point:
        unresolved.append("study-level time-point structure")
    if (
        not insight.replicate_information
        or "could not be established"
        in insight.replicate_information.lower()
        or "type unspecified" in insight.replicate_information.lower()
        or "not established"
        in insight.replicate_information.lower()
    ):
        unresolved.append("complete replicate structure")

    if unresolved:
        explanation += (
            " Not established from the available evidence: "
            + ", ".join(unresolved)
            + "."
        )

    insight.confidence_explanation = explanation

    return insight
