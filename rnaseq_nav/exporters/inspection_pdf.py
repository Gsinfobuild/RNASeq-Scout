"""A readable inspection report with the complete machine-readable snapshot attached."""
from functools import lru_cache
from io import BytesIO
from pathlib import Path
import re

from reportlab import __file__ as reportlab_path
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfdoc, pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from rnaseq_nav.exporters.inspection import inventory, json_bytes, read, records_for, snapshot, unique

W, H = A4
LEFT, RIGHT, FLOOR = 42, W - 42, 51
WIDTH = RIGHT - LEFT
INK, BODY, TEAL, MUTED = "#12314A", "#223D51", "#00756C", "#486176"
WASH, RULE = "#EFF6F7", "#D7E4E9"


@lru_cache(maxsize=1)
def fonts():
    # The ReportLab distribution provides Bitstream Vera on hosts without DejaVu.
    for directory, names in [
        (Path("/usr/share/fonts/truetype/dejavu"), ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf")),
        (Path(reportlab_path).parent / "fonts", ("Vera.ttf", "VeraBd.ttf")),
    ]:
        if all((directory / name).is_file() for name in names):
            for alias, name in zip(("ScoutText", "ScoutBold"), names):
                pdfmetrics.registerFont(TTFont(alias, str(directory / name)))
            return "ScoutText", "ScoutBold"
    return "Helvetica", "Helvetica-Bold"


def display(value):
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, (list, tuple)):
        return "  /  ".join(display(v) for v in value)
    if isinstance(value, dict):
        return "  /  ".join(f"{k.replace('_', ' ')} = {display(v)}" for k, v in value.items()
                            if v not in ("", None, [], {}))
    return " ".join(str(value if value is not None else "Unknown").split())


def wrap(text, font, size, width):
    """Linear text wrapping with hard breaks for sequences, file URLs and checksums."""
    lines, line, used = [], [], 0
    space = pdfmetrics.stringWidth(" ", font, size)
    for word in display(text).split():
        length = pdfmetrics.stringWidth(word, font, size)
        if line and used + space + length > width:
            lines.append(" ".join(line))
            line, used = [], 0
        if length > width:
            part, length = [], 0
            for char in word:
                advance = pdfmetrics.stringWidth(char, font, size)
                if part and length + advance > width:
                    lines.append("".join(part))
                    length, part = 0, []
                length += advance
                part.append(char)
            word = "".join(part)
        used += (space if line else 0) + length
        line.append(word)
    if line:
        lines.append(" ".join(line))
    return lines


def attach_json(canvas, data, filename):
    """Embed the exact same UTF-8 bytes as the standalone JSON download."""
    doc = canvas._doc
    name = pdfdoc.PDFString(filename)
    stream = pdfdoc.PDFStream(pdfdoc.PDFDictionary({
        "Type": pdfdoc.PDFName("EmbeddedFile"),
        "Params": pdfdoc.PDFDictionary({"Size": len(data)}),
    }), data, filters=[pdfdoc.PDFZCompress])
    spec = pdfdoc.PDFDictionary({"Type": pdfdoc.PDFName("Filespec"), "F": name, "UF": name,
        "Desc": pdfdoc.PDFString("Complete RNASeq Scout inspection in JSON"),
        "EF": pdfdoc.PDFDictionary({"F": doc.Reference(stream)})})
    tree = pdfdoc.PDFDictionary({"Names": pdfdoc.PDFArray([name, doc.Reference(spec)])})
    doc.Catalog.Names = pdfdoc.PDFDictionary({"EmbeddedFiles": doc.Reference(tree)})


class Report:
    def __init__(self, data, raw):
        self.data, self.summary = data, data["decision_summary"]
        self.code = self.summary["accession"]
        self.regular, self.bold = fonts()
        self.buffer = BytesIO()
        self.c = Canvas(self.buffer, pagesize=A4, pageCompression=1, pdfVersion=(1, 7))
        self.c.setTitle(f"{self.code} | RNASeq Scout inspection")
        self.c.setAuthor("RNASeq Scout")
        self.section, self.number = "", 0
        attach_json(self.c, raw, re.sub(r"[^A-Za-z0-9_-]", "_", self.code) + "_inspection.json")
        self.page()

    def text(self, x, y, content, size=10, color=BODY, bold=False, right=False):
        self.c.setFillColor(HexColor(color))
        self.c.setFont(self.bold if bold else self.regular, size)
        (self.c.drawRightString if right else self.c.drawString)(x, y, str(content))

    def block(self, x, top, width, height, color):
        self.c.setFillColor(HexColor(color))
        self.c.rect(x, top-height, width, height, stroke=0, fill=1)

    def page(self):
        if self.number:
            self.c.showPage()
        self.number += 1
        self.block(0, H, W, 5, TEAL)
        self.text(LEFT, H-34, "RNASeq", 13, INK, True)
        self.text(LEFT+61, H-34, "Scout", 13, TEAL, True)
        self.text(RIGHT, H-34, "ACCESSION REPORT    /    " + self.code, 9, MUTED, True, True)
        self.block(LEFT, H-45, WIDTH, 0.7, RULE)
        self.block(LEFT, 40, WIDTH, 0.7, RULE)
        self.text(LEFT, 24, self.code + "   /   Repository metadata and Scout interpretation", 8, MUTED)
        self.text(RIGHT, 24, f"{self.number:02d}", 9, INK, True, True)
        self.y = H - 61

    def need(self, points):
        if self.y - points < FLOOR:
            self.page()
            if self.section:
                self.text(LEFT, self.y-9, self.section.upper() + "   /   CONTINUED", 8, TEAL, True)
                self.y -= 23

    def heading(self, title, *, fresh=False, reserve=64):
        if (fresh and self.y < H-62) or self.y - reserve < FLOOR:
            self.page()
        self.section = title
        self.c.bookmarkHorizontalAbsolute(title, self.y + 8)
        self.c.addOutlineEntry(title, title, level=0)
        self.text(LEFT, self.y-16, title, 14, INK, True)
        self.y -= 28

    def paragraph(self, content, size=9.5, color=BODY, bold=False, indent=0, gap=7):
        lines = wrap(content, self.bold if bold else self.regular, size, WIDTH-indent)
        for line in lines:
            self.need(size*1.43)
            self.text(LEFT+indent, self.y-size, line, size, color, bold)
            self.y -= size*1.43
        if lines:
            self.y -= gap

    def row(self, label, value, *, url=False):
        if value in (None, "", [], {}):
            return
        label_lines = wrap(label, self.bold, 8.4, 139)
        value_lines = wrap(value, self.regular, 9.1, WIDTH-160)
        count = max(len(label_lines), len(value_lines))
        self.need(min(count, 4)*13 + 9)
        self.block(LEFT, self.y, WIDTH, 0.55, RULE)
        self.y -= 5
        for i in range(count):
            self.need(13)
            if i < len(label_lines):
                self.text(LEFT+2, self.y-9, label_lines[i], 8.4, MUTED, True)
            if i < len(value_lines):
                self.text(LEFT+157, self.y-9, value_lines[i], 9.1, TEAL if url else BODY)
                if url and re.match(r"^https?://[^\s]+$", str(value), re.I):
                    self.c.linkURL(str(value), (LEFT+157, self.y-12, RIGHT, self.y+1), relative=0)
            self.y -= 13
        self.y -= 5

    def group(self, name):
        lines = wrap(name, self.bold, 8.7, WIDTH-14)
        self.need(40 + min(3, len(lines))*13)
        for line in lines:
            self.need(22)
            self.block(LEFT, self.y-3, WIDTH, 19, WASH)
            self.text(LEFT+7, self.y-16, line, 8.7, TEAL, True)
            self.y -= 19
        self.y -= 6

    def fields(self, obj, pairs):
        for label, key in pairs:
            self.row(label, read(obj, key))

    def first_page(self):
        s = self.summary
        self.section = "Decision summary"
        self.c.bookmarkPage("summary")
        self.c.addOutlineEntry(self.section, "summary", level=0)
        when = str(self.data.get("inspected_at") or "")[:10]
        self.text(LEFT, self.y-8, s["level"].upper() + (f"    /    {when} UTC" if when else ""), 8.5, TEAL, True)
        self.y -= 18
        title = str(s["title"])
        if len(title) > 176:
            title = title[:173].rsplit(" ", 1)[0] + "..."
        self.paragraph(title, 16, INK, True, gap=11)
        accent, tint = {"yes": (TEAL, "#E5F5EF"), "review": ("#895214", "#FFF3DA"),
                        "no": ("#89394A", "#FBEFF1"), "other": ("#334E88", "#EAF1FC")}[s["tone"]]
        self.block(LEFT, self.y, WIDTH, 61, tint)
        self.block(LEFT, self.y, 4, 61, accent)
        self.text(LEFT+14, self.y-18, "CONVENTIONAL BULK RNA-SEQ", 8, accent, True)
        self.text(LEFT+14, self.y-43, s["verdict"], 14, accent, True)
        self.y -= 75
        for index, key in enumerate(("Samples", "Experiments", "Runs", "Bases")):
            x = LEFT + index*(WIDTH/4)
            number = s["counts"][key]
            value = display(number) if number is not None else "Unknown"
            if number and key == "Bases" and number >= 1000000:
                value = f"{number/1e9:.2f} Gb" if number >= 1e9 else f"{number/1e6:.1f} Mb"
            self.text(x, self.y-9, key.upper(), 8, MUTED, True)
            self.text(x, self.y-29, value, 13, INK, True)
        self.y -= 39
        self.paragraph(s["scope"] + " Run counts do not establish biological replication.", 8.6, MUTED)
        self.row("Assay", s["assay"])
        self.row("Organism", s["organisms"][:3])
        self.row("Read structure", s["layouts"][:3] + s["platforms"][:2])
        if s["groups"]:
            self.row("Sample labels", [f"{name} ({count})" for name, count in list(s["groups"].items())[:4]]
                     + (["See sample map"] if len(s["groups"]) > 4 else []))
        self.row("Classification confidence", s["confidence"])
        self.row("Suitability", s["suitability"] if not s["partial"] else "Review the complete study first")
        self.row("Readiness", s["readiness"] if not s["partial"] else "Partial coverage")
        count = len(s["supplementary_files"])
        extra = f" GEO lists {count} supplementary file{'s' if count != 1 else ''}." if count else ""
        self.row("Files", s["files"] + extra)
        self.y -= 7
        if s["rationale"]:
            self.paragraph(display(s["rationale"])[:340] + ("..." if len(display(s["rationale"])) > 340 else ""), 9.4)
        self.heading("Recommended next steps", reserve=86)
        for n, action in enumerate(s["actions"], 1):
            self.need(34)
            self.text(LEFT+2, self.y-10, str(n).zfill(2), 9, TEAL, True)
            self.paragraph(action, 9.6, indent=25, gap=6)
        self.need(43)
        self.y -= 6
        self.paragraph("This report assesses metadata. Sequencing reads have not been examined. The PDF attachment contains the complete inspection JSON, including the original fields and lookup warnings.", 8.6, MUTED)

    def details(self):
        d, s = self.data, self.summary
        m = d.get("metadata") or {}
        self.heading("Experiment and data structure", fresh=True)
        self.paragraph("Conventional bulk RNA-seq compatible?  " + s["compatible"], 10, TEAL, True)
        self.row("Inspected at", d.get("inspected_at"))
        self.row("Report format", d.get("report_schema"))
        self.fields(m, [("BioProject", "project.accession"), ("Study", "study.accession"),
                        ("Study title", "study.title"), ("Study description", "study.description"),
                        ("Experiment", "experiment.accession"), ("Experiment title", "experiment.title"),
                        ("Sample", "sample.accession"), ("BioSample", "sample.biosample"),
                        ("Sample name", "sample.name"), ("Sample title", "sample.title"),
                        ("Organism", "sample.organism"), ("Sample description", "sample.description")])
        self.fields(m.get("experiment"), [("Library name", "library_name"), ("Strategy", "library_strategy"),
                    ("Source", "library_source"), ("Selection", "library_selection"),
                    ("Read layout", "layout"), ("Platform", "platform"), ("Instrument", "instrument")])
        for name in ("Spots", "Bases"):
            self.row("Total " + name.lower(), s["counts"][name] if s["counts"][name] is not None else "Incomplete or unavailable")
        self.fields(d.get("metadata_insight"), [("Study type", "study_type"), ("Biological system", "biological_system"),
                                              ("Experimental focus", "experimental_focus")])
        self.heading("Design and analysis plan")
        self.row("Reported sample groups", read(d, "design_insight.reported_groups.counts"))
        self.fields(d.get("design_insight"), [
            ("Design", "design_description"), ("Confidence", "design_confidence"),
            ("Condition", "condition"), ("Control", "control"), ("Treatment", "treatment"),
            ("Time point", "time_point"), ("Replication", "replicate_information"),
            ("Sample condition", "sample_condition"), ("Sample treatment", "sample_treatment"),
            ("Sample time", "sample_time_point"), ("Sample age", "sample_age"),
            ("Sample stage", "sample_developmental_stage"), ("Missing information", "missing_information")])
        self.fields(d.get("study_experimental_landscape"), [
            ("Assay families", "assay_family_counts"), ("Contexts", "context_counts")])
        if s["partial"]:
            self.paragraph("Only a subset was retrieved. The proposed plan is conditional on checking the remaining records.", color=MUTED)
        self.fields(d.get("analysis_plan"), [("Workflow", "workflow"), ("Alignment", "alignment"),
            ("Quantification", "quantification"), ("Differential analysis", "differential_analysis"),
            ("Provisional design", "design_formula"), ("Replication check", "replicate_status"),
            ("Plan confidence", "confidence"), ("Reasoning", "rationale")])
        if read(d, "analysis_plan.recommendations") != s["actions"]:
            self.row("Advice", read(d, "analysis_plan.recommendations"))
        self.heading("Decision evidence and limitations")
        self.row("Assay interpretation", s["rationale"])
        self.row("Assay evidence", read(d, "modality_insight.observed_evidence"))
        self.row("Suitability rationale", read(d, "suitability_insight.rationale"))
        self.fields(d.get("reanalysis_readiness"), [("Readiness rationale", "rationale"),
            ("Unconfirmed", "not_established"), ("Missing", "missing_information")])
        self.row("Validation errors", read(d, "validation.errors"))
        self.row("Validation warnings", read(d, "validation.warnings"))
        for item in read(d, "validation.issues", []):
            self.row(f"{item['severity']} / {item['field']}", item.get("message"))
        if s["warnings"]:
            for warning in s["warnings"]:
                self.paragraph(warning, 9, MUTED, gap=5)
        else:
            self.paragraph("No additional warnings were recorded.", 9, MUTED)

    def evidence(self):
        d = self.data
        self.heading("Samples, libraries and runs", fresh=True)
        seen = {}
        def protocol(label, value):
            if not value:
                return
            if value not in seen:
                seen[value] = f"Method {len(seen)+1}"
                self.row(label + " / " + seen[value], value)
            else:
                self.row(label, seen[value] + " (as above)")
        m = d.get("metadata") or {}
        for attr in read(m, "sample.attributes", []):
            if (read(m, "sample.accession", "").startswith("GSM") and
                    read(attr, "name", "").startswith(("data_processing", "extract_protocol", "growth_protocol",
                                                       "treatment_protocol", "supplementary_file", "geo_platform"))):
                continue
            self.row(read(attr, "display_name") or read(attr, "name", "Attribute"), read(attr, "value"))
        protocol("Library preparation", read(m, "experiment.construction_protocol"))
        package = read(m, "source_records.SRA_package", {})
        if package:
            protocol("Experiment design", package.get("design"))
            if package.get("protocol") != read(m, "experiment.construction_protocol"):
                protocol("SRA preparation", package.get("protocol"))
        else:
            protocol("Package methods", read(m, "experiment.package_methods"))
        for context in read(m, "assay_context_evidence", []):
            self.group("GEO evidence   /   " + str(read(context, "sample_accession", "")))
            self.fields(context, [("Verified relation", "relationship_verified"), ("Sample", "sample_title"),
                ("Description", "sample_description"), ("Series", "series_accession"), ("Title", "series_title"),
                ("Design", "series_description")])
            protocol("GEO protocol", read(context, "sample_protocol"))
        reported, deposited = set(), set()
        description = read(m, "study.description", "")
        def geo_fields(sources):
            for code, fields in (sources or {}).items():
                if not code.startswith(("GSM", "GSE")) or code in reported:
                    continue
                reported.add(code)
                for key, values in fields.items():
                    label = key.partition("_")[2]
                    if (label.startswith(("data_processing", "platform_id", "pubmed_id",
                            "treatment_protocol", "growth_protocol", "molecule_", "type", "relation",
                            "last_update_date", "submission_date", "status", "overall_design", "summary"))):
                        for value in unique(values):
                            if ((label, value) in deposited or value.upper() == "NONE"
                                    or (label in ("overall_design", "summary") and value in description)):
                                continue
                            deposited.add((label, value))
                            self.row(code + " / " + label.replace("_", " "), value, url=str(value).startswith("http"))
        geo_fields(m.get("source_records"))
        def experiment(row):
            self.row("Library / sample", unique(row.get(k) for k in (
                "experiment_accession", "sample_accession", "biosample_accession", "organism")))
            self.row("Title", row.get("experiment_title"))
            self.row("Sequencing", unique(row.get(k) for k in (
                "library_strategy", "library_source", "library_selection", "layout", "instrument", "platform")))
            self.row("Runs", row.get("run_accessions"))
        seen_rows = set()
        records = records_for(d)
        compact = len(records) > 24
        if records:
            self.paragraph("Repeated protocols and processing notes are shown at their first occurrence. The attached JSON retains the original fields for every retrieved sample.", 8.7, MUTED)
        for n, row in enumerate(records, 1):
            if compact:
                self.row(row.get("sample_accession") or f"Library {n}", unique([
                    row.get("experiment_accession"), row.get("biosample_accession"), row.get("library_strategy"),
                    row.get("layout"), row.get("experiment_title"), *row.get("run_accessions", [])]))
                seen_rows.add(row.get("experiment_accession"))
                continue
            self.group(f"Retrieved record {n}   /   " + (row.get("sample_accession") or row.get("experiment_accession") or "Unresolved"))
            experiment(row)
            seen_rows.add(row.get("experiment_accession"))
            for attr in row.get("sample_attributes", []):
                if not attr.get("name", "").startswith(("data_processing", "extract_protocol", "growth_protocol",
                                                          "treatment_protocol", "supplementary_file", "geo_platform")):
                    self.row(attr.get("name", "Attribute"), attr.get("value"))
            protocol("Preparation", row.get("construction_protocol"))
            geo_fields(row.get("source_records"))
        if d.get("sample_design_evidence"):
            self.heading("Sample annotations")
            self.paragraph("The labels below are sample-level observations and interpretations. Confirm groups and independent replicates against the source study.", color=MUTED)
            for row in d["sample_design_evidence"]:
                self.row(row.get("sample_accession") or row.get("biosample_accession") or row.get("experiment_accession") or "Sample",
                         {k: row.get(k) for k in ("condition", "reported_genotype", "control", "treatment", "time_point",
                             "age", "replicate_status", "review_notes", "retrieval_status")})
        extra = [r for r in read(d, "linked_records.experiments", []) if r.get("experiment_accession") not in seen_rows]
        if extra:
            self.heading("Additional parent-study records")
            self.paragraph("These experiments provide context. They are excluded from the selected accession's counts.")
            for n, row in enumerate(extra, 1):
                self.group(f"Linked experiment {n}")
                experiment(row)
        runs = inventory(d)[2]
        self.heading("Run inventory and file availability")
        self.paragraph(self.summary["files"])
        for location in self.summary["supplementary_files"]:
            self.row("GEO supplementary file", location, url=True)
        for code, row in runs.items():
            self.row(code, {"experiment": row.get("experiment_id"), "sample": row.get("sample_id"),
                            "spots": row.get("total_spots"), "bases": row.get("total_bases"),
                            "public": row.get("public") if row.get("public") is not None else "unknown"})
        for row in read(d, "file_evidence.preflight", []):
            run = row.get("run_accession", "Run")
            self.group("ENA   /   " + run)
            self.fields(row, [("Status", "availability"), ("Layout", "library_layout"),
                             ("Reads", "reported_read_count"), ("Review", "preflight_note")])
            for item in read(d, "file_evidence.listings", {}).get(run, {}).get("fastq_files", []):
                self.row("FASTQ", item.get("url"), url=True)
                self.row("Reported MD5", item.get("md5"))
                self.row("Reported bytes", item.get("bytes"))
        for code, files in read(d, "file_evidence.archive_files", {}).items():
            self.group("SRA archive   /   " + code)
            for item in files:
                self.row(item.get("semantic_name") or "Archive file", unique([item.get("filename"),
                         str(item["size"]) + " bytes" if item.get("size") else "", item.get("md5")]))
                self.row("Archive location", item.get("url"), url=True)
        self.heading("Sources and provenance")
        source = d.get("source_aware_evidence") or {}
        if not source.get("items"):
            from rnaseq_nav.evidence.evidence_ledger import _record_url
            self.row("Submitted record", _record_url(self.code), url=True)
        if read(d, "inspection_options.publications") is False:
            self.paragraph("Publication lookup was disabled for this inspection.", color=MUTED)
        self.fields(source, [("Retrieval", "retrieval_status"), ("Search terms", "searched_accessions"),
                             ("Source discrepancies", "source_conflicts")])
        for item in source.get("items") or []:
            self.group(item.get("identifier") or "Repository record")
            self.fields(item, [("Title", "title"), ("Source", "source_name"), ("Link confidence", "confidence")])
            self.row("Record", item.get("url"), url=True)
            for key, value in (item.get("details") or {}).items():
                if key == "methods_evidence" and isinstance(value, list):
                    for entry in value:
                        if isinstance(entry, dict):
                            self.row("Methods evidence", entry.get("observations") or entry.get("section"))
                    continue
                self.row(key.replace("_", " ").capitalize(), value)
        self.row("Ledger entries", len(d.get("evidence_ledger") or []))
        self.paragraph("Open the PDF reader's Attachments panel to retrieve the full JSON record. It contains the evidence ledger, sample attributes, retrieved source fields, file listings, processing decisions and validation results. The same record is available from the JSON download.", color=MUTED)

    def render(self):
        self.first_page()
        self.details()
        self.evidence()
        self.c.save()
        return self.buffer.getvalue()


def render_pdf(data, raw=None):
    return Report(data, raw if raw is not None else json_bytes(data)).render()


def build_pdf(result, accession=None, files=None):
    return render_pdf(snapshot(result, accession, files))
