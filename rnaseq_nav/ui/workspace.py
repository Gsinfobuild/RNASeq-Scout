"""Presentation helpers. The inspection engine owns all scientific verdicts."""
from collections import defaultdict
from html import escape
import re


def read(obj, path, default=None):
    for part in path.split("."):
        obj = obj.get(part) if isinstance(obj, dict) else getattr(obj, part, None)
    return default if obj is None or obj == "" else obj


def decision(result, summary=None):
    from rnaseq_nav.exporters.inspection import brief
    s = summary or brief(result)
    return {"Bulk assessment": s["verdict"], "tone": s["tone"], "Next step": s["actions"][0],
            "Assay": s["assay"], "Suitability": "Check coverage" if s["partial"] else s["suitability"],
            "Readiness": "Check coverage" if s["partial"] else s["readiness"]}


def checks(result):
    fields = [
        ("condition", "Condition", "Defines the groups", "Sample descriptions"),
        ("control", "Control", "Identifies the reference group", "Study design"),
        ("treatment", "Treatment", "Distinguishes exposure from genotype", "BioSample attributes"),
        ("time_point", "Sampling time", "Places samples in time", "Collection notes"),
        ("replicate_information", "Replication", "Separates independent samples from repeated runs", "Methods and sample IDs"),
    ]
    return [{"Field": name, "Scout summary": read(result, "design_insight." + key, "Unresolved"),
             "Why it matters": why, "Where to check": source} for key, name, why, source in fields]


def file_note(rows, requested):
    if not rows:
        return "No listing result. See Data & plan." if requested else "Not checked. Enable ENA file lookup under inspection options."
    n = sum(bool(r.get("fastq_urls")) for r in rows)
    return f"ENA lists file links for {n} of {len(rows)} displayed run records. Read quality and access are unverified."


STYLE = """
<style>
section[data-testid="stSidebar"] {display:block!important;background:#f2f7f8!important}
section[data-testid="stSidebar"] > div {background:transparent!important}
.stMain .block-container {max-width:1180px!important;padding-top:1.75rem!important;padding-bottom:2rem!important}
.sc-brand-row {display:flex;align-items:center;gap:.6rem;margin-bottom:.15rem}
.sc-brand {font-size:1.85rem;font-weight:750;letter-spacing:-.04em;color:#123150;line-height:1.15}
.sc-ver {font-size:.75rem;font-weight:600;color:#08695f;background:#eaf7f3;border:1px solid #b8ded4;border-radius:999px;padding:.1rem .55rem;letter-spacing:.02em}
.sc-sub {font-size:1.12rem;font-weight:650;color:#1b3a54;margin:.1rem 0 .4rem}
.sc-lead {color:#2a465c;margin:0 0 .35rem;line-height:1.5;font-size:.96rem}
.sc-note {color:#5b7487;margin:.2rem 0 .65rem;line-height:1.4;font-size:.82rem}
.sc-call {border-left:5px solid var(--ink);padding:1.25rem;background:var(--wash);border-radius:6px;margin:.5rem 0 1rem}
.sc-call b {display:block;font-size:1.45rem;line-height:1.3;color:var(--ink);margin:.25rem 0}
.sc-call small {letter-spacing:.09em;font-weight:700;color:var(--ink)}
.sc-call.yes {--ink:#006758;--wash:#eaf7f3}
.sc-call.review {--ink:#834600;--wash:#fff6df}
.sc-call.no {--ink:#982e40;--wash:#fff0f2}
.sc-call.other {--ink:#384f94;--wash:#edf2ff}
.sc-grid {display:grid;grid-template-columns:repeat(auto-fit,minmax(205px,1fr));gap:.8rem;margin-bottom:1rem}
.sc-grid div {background:white;border:1px solid #cbdbe1;border-radius:9px;padding:1rem;color:#132f45;overflow-wrap:anywhere}
.sc-grid strong {display:block;color:#08695f;font-size:.86rem;margin-bottom:.4rem}
.sc-call span {color:#162e42}
div[data-testid="stButton"] button[kind="primary"] {background:#00685f!important;border-color:#00685f!important;color:white!important}
div[data-baseweb="tab-list"] {overflow-x:auto;gap:1rem}
button[role="tab"] {height:auto;min-height:44px;white-space:nowrap}
button[role="tab"][aria-selected="true"] {border-bottom:3px solid #00786c!important}
@media(max-width:700px){.stMain .block-container{width:100%!important;padding-inline:1rem!important}
div[data-baseweb="tab-list"]{flex-wrap:wrap;height:auto;gap:.25rem .8rem}}
.sc-stats {display:flex;flex-wrap:wrap;gap:.5rem;margin:.35rem 0 .2rem}
.sc-stats div {display:flex;align-items:baseline;gap:.45rem;padding:.35rem .75rem;background:#f3f8fa;border:1px solid #c9dce2;border-radius:999px;color:#3b586e;font-size:.82rem}
.sc-stats b {color:#075e59;font-size:.98rem;font-variant-numeric:tabular-nums}
</style>
"""


def introduction(st):
    st.markdown(
        '<div class="sc-brand-row">'
        '<div class="sc-brand">RNASeq Scout</div>'
        '<span class="sc-ver">v1.0</span>'
        '</div>'
        '<div class="sc-sub">Evidence-Aware Pre-Analysis Screening of Public SRA and GEO Datasets</div>'
        '<p class="sc-lead">'
        'Evaluate sequencing modality, experimental design, and biological replication '
        '<strong>before downloading raw reads</strong>. RNASeq Scout integrates SRA, BioSample, '
        'and GEO metadata into a single auditable report—separating conventional bulk RNA-seq '
        'from specialized assays and flagging missing or conflicting records.'
        '</p>'
        '<p class="sc-lead">'
        '<strong>Inspect</strong> a single accession, <strong>Compare</strong> up to 50 candidates, '
        'or <strong>Discover</strong> public SRA experiments—with exportable PDF, JSON, and draft sample sheets.'
        '</p>'
        '<div class="sc-note">Metadata-only screening; read quality and biological replication require verification prior to downstream analysis.</div>',
        unsafe_allow_html=True,
    )


def usage_display(slot, tracker):
    fields = [("total_inspections", "Inspections"),
              ("successful_inspections", "Successful"),
              ("failed_inspections", "Failed"),
              ("unique_accessions", "Unique accessions")]
    try:
        counts = tracker.detailed_summary()
        values = [f"{int(counts[key]):,}" for key, _ in fields]
        scope = "Shared tracker" if tracker.using_turso else "Local tracker"
        note = scope + " · Repeat inspections count toward the total; unique counts include failed attempts."
    except Exception:
        values = ["—"] * len(fields)
        note = "Usage counts are temporarily unavailable. You can still inspect datasets."
    pills = "".join(f"<div><span>{label}</span><b>{value}</b></div>"
                    for (_, label), value in zip(fields, values))
    slot.markdown('<div class="sc-stats" role="group" aria-label="Inspection statistics">'
                  + pills + '</div><div class="sc-note">' + note + '</div>', unsafe_allow_html=True)


def overview(st, result, summary=None):
    from rnaseq_nav.exporters.inspection import brief
    summary = summary or brief(result)
    d = decision(result, summary)
    title = read(result, "experiment_at_glance.study_title") or read(result, "metadata.experiment.title", "")
    st.markdown(f'<div class="sc-call {d["tone"]}"><small>CONVENTIONAL BULK RNA-SEQ</small>'
                f'<b>{escape(d["Bulk assessment"])}</b><span>{escape(d["Next step"])}</span></div>',
                unsafe_allow_html=True)
    if title:
        st.write(str(title))
    link = source_link(read(result, "accession", ""))
    if link:
        st.markdown("Open the submitted record · " + link)
    st.caption("This assessment covers the retrieved records. Scout has not examined the sequencing reads.")
    cards = [(k, d[k]) for k in ("Assay", "Suitability", "Readiness")]
    st.markdown('<div class="sc-grid">' + ''.join(
        f'<div><strong>{k}</strong>{escape(str(v))}</div>' for k, v in cards) + '</div>', unsafe_allow_html=True)
    counts = summary["counts"]
    st.caption(summary["level"] + " · " + summary["scope"])
    columns = st.columns(4)
    for column, name in zip(columns, ("Samples", "Experiments", "Runs", "Bases")):
        value = counts[name]
        rendered = "Unknown" if value is None else f"{value:,}"
        if name == "Bases" and value and value >= 1e6:
            rendered = f"{value / 1e9:.2f} Gb" if value >= 1e9 else f"{value / 1e6:.1f} Mb"
        column.metric(name, rendered)
    for key, label in (("organisms", "Organism"), ("layouts", "Layout"), ("platforms", "Instrument")):
        if summary[key]:
            st.write(f"**{label}**  " + " · ".join(summary[key][:6]))
    if summary["groups"]:
        st.write("**Sample labels**  " + " · ".join(f"{name} ({count})" for name, count in list(summary["groups"].items())[:6]))
    st.caption("Samples count distinct identifiers. Repeated runs do not establish biological replication.")
    file_slot = st.empty()
    st.subheader("Recommended next steps")
    for n, action in enumerate(summary["actions"], 1):
        st.write(f"{n}. {action}")
    st.subheader("What supports this result?")
    insight = read(result, "modality_insight")
    reasons = read(insight, "observed_evidence", [])
    if not reasons:
        st.write("No supporting assay fields were returned. Review the source record.")
    if summary["rationale"]:
        st.write(summary["rationale"])
    for line in reasons[:4]:
        st.write("• " + str(line))
    for warning in read(insight, "warnings", [])[:4]:
        st.warning(str(warning))
    st.caption("See Sequencing for the full interpretation and Evidence & export for the original fields.")
    st.subheader("What still needs checking?")
    st.dataframe(checks(result), hide_index=True, width="stretch")
    st.caption("An unresolved field may be documented elsewhere. Check sample-level labels under Experimental design. Only some comparisons require a control or sampling time.")
    return file_slot


def guidance(st, result):
    st.subheader("Which question can this study address?")
    st.caption("Planning guide only. These checks are not additional validated predictions.")
    rows = checks(result)
    st.dataframe([
        {"Aim": "Bulk expression profiling", "Current evidence": decision(result)["Bulk assessment"], "Check next": "Library type, reference and usable reads"},
        {"Aim": "Compare groups", "Current evidence": rows[0]["Scout summary"], "Check next": "Group membership, independent replication and confounding"},
        {"Aim": "Follow change over time", "Current evidence": rows[3]["Scout summary"], "Check next": "Sampling schedule and repeated measurements"},
        {"Aim": "Compare matched samples", "Current evidence": rows[4]["Scout summary"], "Check next": "Donor or subject IDs. Paired-end reads do not establish matching."},
    ], hide_index=True, width="stretch")


def sample_groups(st, rows):
    import pandas as pd
    groups = defaultdict(set)
    for row in rows:
        key = row.get("biosample_accession") or row.get("sample_accession")
        if key:
            groups[key].add(row.get("condition") or "Unresolved")
    st.subheader("Samples by reported or inferred condition")
    if not groups:
        st.info("No sample identifiers with design rows were retrieved. Try study BioSample retrieval or check the source study.")
        return
    labels = [next(iter(v)) if len(v) == 1 else "Multiple labels · review" for v in groups.values()]
    counts = pd.Series(labels).value_counts().rename_axis("Condition").reset_index(name="Samples")
    st.caption(f"{len(groups)} distinct identifiers across {len(rows)} evidence rows. BioSample IDs take priority. Rows without IDs are excluded. Counts do not establish biological replication.")
    if len(counts) <= 20:
        st.bar_chart(counts, x="Condition", y="Samples", horizontal=True, color="#00786C", height=min(540, 90+38*len(counts)))
    st.dataframe(counts, hide_index=True, width="stretch")
    st.caption("Review worksheet entries are your annotations. Download them before changing datasets. They do not change Scout's assessment.")


def source_link(value):
    code = str(value).strip().upper()
    if not re.fullmatch("[A-Z]+[0-9]+", code):
        return ""
    path = ("geo/query/acc.cgi?acc=" if code.startswith(("GSE", "GSM")) else
            "biosample/?term=" if code.startswith("SAM") else
            "bioproject/?term=" if code.startswith("PRJ") else "sra/?term=")
    return f"[{code}](https://www.ncbi.nlm.nih.gov/{path}{code})"


def relationships(st, result, linked):
    st.subheader("Follow the accession links")
    links = [source_link(read(result, "metadata."+k+".accession", "")) for k in ("project","study")]
    st.markdown(" · ".join(filter(None, links)) or "No parent identifiers retrieved.")
    records = (read(linked, "experiments", []) or read(result, "experiment_at_glance.study_experiments", [])
               or read(result, "metadata.study_experiments", []))
    if not records:
        from rnaseq_nav.exporters.inspection import inventory
        cols = [source_link(read(result, "metadata."+k+".accession", "")) for k in ("experiment","sample")]
        cols.append(source_link(read(result, "metadata.sample.biosample", "")))
        cols.extend(map(source_link, inventory(result)[2]))
        st.markdown(" · ".join(filter(None, cols)) or "No child identifiers retrieved.")
        return
    st.caption(f"Browse {len(records)} retrieved records. Coverage may be partial. Select a record to open its source links.")
    index = st.selectbox("Experiment or sample", range(len(records)), format_func=lambda i:
        f'{i+1} · {read(records[i], "experiment_accession", "No experiment ID")} · {read(records[i], "sample_accession", "")}',
        key="map_"+str(read(result,"accession","")))
    row = records[index]
    st.write(read(row, "experiment_title", "Title unavailable"))
    for name, values in [("Experiment", [read(row,"experiment_accession")]),
                         ("Sample", [read(row,"sample_accession"),read(row,"biosample_accession")]),
                         ("Runs", read(row,"run_accessions",[]))]:
        st.markdown("**"+name+"**  "+(" · ".join(filter(None,map(source_link,values))) or "No linked identifier"))


def open_record(st, code):
    st.session_state["workspace_mode"] = "Inspect"
    st.session_state["chosen_accession"] = code
    st.session_state["accession_entry"] = code


def discover(st, email):
    from rnaseq_nav.discovery.dataset_discovery import DatasetDiscovery
    st.subheader("Find public SRA experiments")
    st.caption("Search by organism and submitted strategy. Search matches still need inspection. For a known GEO series, choose Inspect.")
    with st.form("discover_form"):
        organism = st.text_input("Organism", placeholder="Homo sapiens")
        strategy = st.selectbox("Submitted strategy", ["RNA-Seq", "miRNA-Seq", "ncRNA-Seq"])
        limit = st.select_slider("Maximum search records", [5,10,20], value=10)
        go = st.form_submit_button("Search SRA", type="primary")
    if go:
        st.session_state.pop("found_records", None)
        if not organism.strip():
            st.warning("Enter an organism name.")
            return
        try:
            with st.spinner("Looking up public records…"):
                hits = DatasetDiscovery(email=email).search(organism.strip(), strategy=strategy, max_results=limit, diversity="run")
            rows = [{"Experiment": read(m,"experiment.accession"), "Title": read(m,"experiment.title",""),
                     "Study": read(m,"study.accession",""), "Layout": read(m,"experiment.layout","")} for m in hits]
            st.session_state["found_records"] = (organism.strip(),strategy,rows)
        except Exception as exc:
            st.error("Search could not finish. Retry or inspect a known accession.")
            st.text(str(exc))
    if "found_records" in st.session_state:
        name, strategy, rows = st.session_state["found_records"]
        st.caption(f"Last search · {name} · {strategy} · {len(rows)} readable records")
        if rows:
            st.dataframe(rows, hide_index=True, width="stretch")
            ids = list(dict.fromkeys(r["Experiment"] for r in rows if r["Experiment"]))
            if ids:
                code = st.selectbox("Choose an experiment", ids)
                st.button("Open in Inspect", on_click=open_record, args=(st,code))


def compare(st, folder):
    import json
    import pandas as pd
    path = folder / "summary.csv"
    if not path.exists():
        st.warning("No comparison summary was written. Retry the batch.")
        return
    frame = pd.read_csv(path, keep_default_na=False)
    if frame.empty:
        st.info("No completed records yet.")
        return
    calls = {}
    results = folder / "results.jsonl"
    if results.exists():
        with results.open(encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                try:
                    item = json.loads(line)
                except ValueError:
                    st.warning("One incomplete result was skipped.")
                    continue
                calls[item.get("accession")] = decision(item)["Bulk assessment"]
    frame.insert(1, "Bulk assessment", frame.accession.map(calls).fillna("No assessment"))
    st.subheader("Compare the last submitted batch")
    st.caption("Each row represents an input accession. Related records may belong to the same study. Open an accession to check its evidence.")
    view = frame
    cols = st.columns(3)
    for col, key in zip(cols, ["Bulk assessment","modality","reanalysis_readiness"]):
        if key in frame:
            selected = col.multiselect(key.replace("_"," ").capitalize(), sorted(frame[key].astype(str).unique()), key=folder.name+key)
            if selected:
                view = view[view[key].astype(str).isin(selected)]
    st.caption(f"Showing {len(view)} of {len(frame)} records")
    st.dataframe(view, hide_index=True, width="stretch")
    key = "pick" + folder.name
    picks = st.multiselect("Shortlist accessions from this batch", frame.accession.tolist(),
                           default=st.session_state.get("_"+key, []), key=key)
    st.session_state["_"+key] = picks
    st.download_button("Download full comparison", frame.to_csv(index=False), "comparison.csv","text/csv")
    if picks:
        st.download_button("Download shortlist", frame[frame.accession.isin(picks)].to_csv(index=False),"shortlist.csv","text/csv")
    if not view.empty:
        code = st.selectbox("Inspect one result in detail", view.accession.tolist())
        st.button("Open in Inspect", on_click=open_record, args=(st,code))