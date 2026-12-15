"""Join only after the blind runs have finished. Never score a missing label as a match."""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path
import sys
import gzip
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from reference import FIELDS, normalized
from freeze import sha
from source_panel import read_tsv, write_tsv


def unique(rows, key):
    keys = {r[key] for r in rows}
    if not rows or any(not str(k or "").strip() for k in keys) or len(rows) != len(keys):
        raise ValueError(f"Missing or duplicate {key}")
    return {r[key]:r for r in rows}


def check_partition(references):
    for name in ("case","accession","bioproject","study"):
        unique(references, name)
    for name in ("biosample","gsm"):
        old = {r[name] for r in references if r["cohort"]=="archive" and r[name]}
        if any(r[name] in old for r in references if r["cohort"]=="additional"):
            raise ValueError(f"Overlapping {name}")


def load(panel, source):
    lock = json.loads((panel/"freeze.json").read_text())
    receipt = json.loads((panel/"predictions.json").read_text())
    if set(lock["files"])!={"inputs.jsonl.gz","reference.tsv","review/cases.tsv"}:
        raise ValueError("Unexpected lock schema")
    expected = {panel/k:v for k,v in lock["files"].items()}
    expected.update({panel/"freeze.json":receipt["freeze_sha256"],
                     panel/"predictions.tsv":receipt["predictions_sha256"],
                     source/"sources/sra_summary.jsonl.gz":receipt["summary_sha256"],
                     source/"sources/review_evidence.jsonl.gz":lock["source_sha256"],
                     HERE/"reference.py":lock["rule_sha256"],
                     HERE.parent/"reviewer_closure/source_reference.py":lock["original_rules_sha256"],
                     HERE/"replay.py":receipt["driver_sha256"]})
    if receipt.get("geo_sha256"):
        import hashlib
        h = hashlib.sha256()
        for geo in sorted((source/"sources/geo_soft").glob("*.soft.gz")):
            h.update((geo.name+":"+sha(geo)+"\n").encode())
        if h.hexdigest() != receipt["geo_sha256"]:
            raise ValueError("Archived GEO snapshot changed")
    for file, digest in expected.items():
        if sha(file)!=digest:
            raise ValueError(f"Changed frozen file {file.name}")
    refs = unique(read_tsv(panel/"reference.tsv"),"accession")
    preds = unique(read_tsv(panel/"predictions.tsv"),"accession")
    if refs.keys()!=preds.keys() or len(refs)!=lock["n"] or receipt["n"]!=lock["n"]:
        raise ValueError("Reference/prediction mismatch")
    mapped = set()
    discrepancies = {}
    with gzip.open(source/"sources/sra_summary.jsonl.gz","rt") as f:
        for raw in map(json.loads, f):
            key = raw["accession"]
            tree = ET.fromstring("<ROOT>"+raw["ExpXml"]+"</ROOT>")
            r = refs[key]
            if (key in mapped or tree.find("Experiment").get("acc")!=key or
                tree.find("Study").get("acc")!=r["study"]):
                raise ValueError(f"Foreign or repeated accession {key}")
            changes = []
            for field in ("bioproject", "biosample"):
                submitted, indexed = r[field], tree.findtext(field.capitalize()) or ""
                if submitted != indexed:
                    changes.append(f"{field}: package={submitted!r}, summary={indexed!r}")
            if changes:
                discrepancies[key] = " | ".join(changes)
            mapped.add(key)
    if mapped != refs.keys():
        raise ValueError("Missing source summaries")
    combined = []
    for k, r in refs.items():
        p = preds[k]
        if p.get("gsm_id") and r["gsm"]!=p["gsm_id"]:
            raise ValueError("GSM mismatched to experiment")
        # Keep reference and predicted attributes in separate namespaces.
        combined.append({**r, "identity_discrepancy":discrepancies.get(k, ""), **{"pred_"+a:b for a,b in p.items() if a!="accession"}})
    return combined,receipt


def wilson(k,n):
    if not n:
        return ("","")
    z=1.95996398454
    center=(k+z*z/2)/(n+z*z)
    h=z*math.sqrt(k*(n-k)/n+z*z/4)/(n+z*z)
    return (round(max(0,center-h)*100,2), round(min(1,center+h)*100,2))


def paired_p(w,l):
    """Two-sided exact conditional McNemar test; integer sums avoid underflow."""
    n=w+l
    if not n:
        return 1.
    s=term=1
    for i in range(1,min(w,l)+1):
        term=term*(n-i+1)//i
        s+=term
    log10=(math.log10(2*s)-n*math.log10(2))
    if log10 < -300:
        return "<1e-300"
    return min(1.,float(f"{10**log10:.5g}"))


def metric(cohort, task, subset, method, triples, comparator=""):
    n=len(triples)
    k=sum(y==p for y,p,b in triples)
    lo,hi=wilson(k,n)
    score=dict(cohort=cohort,endpoint=task,subset=subset,method=method,n=n,match=k,
        percent=round(100*k/n,2) if n else "",low95=lo,high95=hi,
        abstain_or_blank=sum(p in ("","uncertain","unresolved") for _,p,_ in triples),
        failed=sum(p=="failed" for _,p,_ in triples),comparator=comparator,
        comparator_match="",wins="",losses="",delta_pp="",paired_p="")
    if comparator and n:
        w=sum(y==p and y!=b for y,p,b in triples)
        l=sum(y!=p and y==b for y,p,b in triples)
        score.update(comparator_match=k-w+l,wins=w,losses=l,delta_pp=round(100*(w-l)/n,2),paired_p=paired_p(w,l))
    return score


def broad(r):
    return {"bulk":"bulk_rna","single_cell":"cell_resolved_rna","single_nucleus":"cell_resolved_rna",
            "small_rna":"small_or_noncoding_rna"}.get(r["family"],"other_specialized_rna")


def summarize(rows, cohort, mode):
    scored=[r for r in rows if r["compatibility"]!="unresolved"]
    p="pred_"+mode
    metrics=[]
    for field, target, suffix in [("compatibility",lambda r:r["compatibility"],""),("broad_modality",broad,"_group")]:
        slices=[("all",scored)]
        slices += [(label,[r for r in scored if r["compatibility"]==label]) for label in ("compatible","incompatible")]
        slices += [("family:"+f,[r for r in scored if r["family"]==f]) for f in sorted({r["family"] for r in scored})]
        slices += [("evidence:"+f,[r for r in scored if r["basis"]==f]) for f in sorted({r["basis"] for r in scored})]
        # Hard subset defined by submitted strategy and source before either decision.
        slices += [("broad_structured_RNA",[r for r in scored if r["pred_strategy"].replace("-","_").upper()=="RNA_SEQ"
                      and r["pred_source"].upper()=="TRANSCRIPTOMIC"])]
        for name,subset in slices:
            metrics.append(metric(cohort,field,name,mode,
                [(target(r),r[p+suffix],r["pred_structured"+suffix]) for r in subset],"structured"))
    eligible=[r for r in scored if r["compatibility"]=="compatible"]
    if any(r["suitability"] not in {"suitable","potentially_suitable","insufficient_information"} for r in eligible):
        raise ValueError("Missing suitability reference")
    for label in ["all","suitable","potentially_suitable","insufficient_information"]:
        subset=[r for r in eligible if label=="all" or r["suitability"]==label]
        metrics.append(metric(cohort,"suitability",label,mode,
            [(r["suitability"],r[p+"_suitability"],"potentially_suitable") for r in subset],"always_potentially_suitable"))
    proposed=[r for r in eligible if r[p+"_suitability"]=="suitable"]
    metrics.append(metric(cohort,"suitable_precision","predicted_suitable_within_ref_bulk",mode,
                          [(r["suitability"],"suitable","") for r in proposed]))
    if mode=="linked":
        for label in ("all","suitable","potentially_suitable"):
            metrics.append(metric(cohort,"context_effect",label,mode,
                           [(r["suitability"],r["pred_linked_suitability"],r["pred_sra_suitability"])
                            for r in eligible if label=="all" or r["suitability"]==label],"sra"))
    return metrics


def label_overlap(row,field,ref,other):
    val=row[other+"_"+field]
    if not val:
        return "no_explicit_label"
    return "same_explicit_label" if val==row[ref+"_"+field] else "different_explicit_label"


def design(rows):
    metrics=[]
    for ref,pred in (("geo","sra"),("sra","gsm")):
        pairs=[r for r in rows if r["cohort"]=="archive" and r["gsm"]]
        any_labels=Counter()
        other = "sra" if ref == "geo" else "geo"
        for field in FIELDS:
            subset=[r for r in pairs if r[ref+"_"+field]]
            any_labels.update(r["case"] for r in subset)
            triples=[(r[ref+"_"+field],normalized(r["pred_"+pred+"_"+field])
                      if r["pred_"+pred+"_status"]=="ok" else "failed", "") for r in subset]
            metrics.append(metric("archive","design_against_"+ref,field,pred,triples))
            for kind in ("same_explicit_label","different_explicit_label","no_explicit_label"):
                split = [t for r,t in zip(subset,triples) if label_overlap(r,field,ref,other)==kind]
                metrics.append(metric("archive","design_against_"+ref+"_"+kind,field,pred,split))
        checks, multiple = [], []
        for r in pairs:
            if r["case"] in any_labels:
                ok = r["pred_"+pred+"_status"]=="ok" and all(
                    not r[ref+"_"+f] or r[ref+"_"+f]==normalized(r["pred_"+pred+"_"+f]) for f in FIELDS)
                checks.append(("match","match" if ok else "miss",""))
                if any_labels[r["case"]] >= 2:
                    multiple.append(checks[-1])
        metrics.append(metric("archive","design_against_"+ref,"all_available_on_project",pred,checks))
        metrics.append(metric("archive","design_against_"+ref,"at_least_two_fields",pred,multiple))
    # Direct-field recovery is reported separately from the paired transfer endpoint.
    for cohort in ("archive","additional"):
        for field in FIELDS:
            subset=[r for r in rows if r["cohort"]==cohort and r["sra_"+field]]
            metrics.append(metric(cohort,"direct_attribute_recovery",field,"sra",
                [(r["sra_"+field],normalized(r["pred_sra_"+field]) if r["pred_sra_status"]=="ok" else "failed","")
                 for r in subset]))
    return metrics


def score(archive, additional, root):
    all_rows, metrics, counts, confusion, versions = [],[],{},[],set()
    for name,path in [("additional",additional),("archive",archive)]:
        rows,receipt=load(root/name,path)
        versions.add(receipt["package_sha256"])
        if any(r["cohort"]!=name for r in rows):
            raise ValueError("Foreign cohort")
        all_rows.extend(rows)
        submitted = len(rows)
        rows = [r for r in rows if not r["identity_discrepancy"]]
        counts[name]=dict(projects=submitted, identity_verified=len(rows), quarantined=submitted-len(rows),
                          compatibility=Counter(r["compatibility"] for r in rows),
                          suitability=Counter(r["suitability"] for r in rows if r["suitability"]),
                          sra_status=Counter(r["pred_sra_status"] for r in rows),
                          geo_pairs=sum(bool(r["gsm"]) for r in rows),
                          family=Counter(r["family"] for r in rows),
                          unresolved_reasons=Counter(r["basis"] for r in rows if r["family"]=="unresolved"))
        if name=="archive":
            counts[name]["gsm_status"]=Counter(r["pred_gsm_status"] for r in rows)
            counts[name]["linked_status"]=Counter(r["pred_linked_status"] for r in rows)
            for ref in ("sra","geo"):
                counts[name]["paired_"+ref+"_field_counts"]=Counter(
                    sum(bool(r[ref+"_"+f]) for f in FIELDS) for r in rows if r["gsm"])
        for mode in (["sra","linked"] if name=="archive" else ["sra"]):
            metrics.extend(summarize(rows,name,mode))
            for endpoint in ["compatibility","suitability"]:
                for method in [mode]+(["structured"] if endpoint=="compatibility" else []):
                    key="pred_"+method+("_suitability" if endpoint=="suitability" else "")
                    table=Counter((r[endpoint],r[key]) for r in rows if r[endpoint] and r[endpoint]!="unresolved")
                    confusion.extend(dict(cohort=name,endpoint=endpoint,method=method,reference=y,prediction=p,n=n)
                                     for (y,p),n in sorted(table.items()))
    check_partition(all_rows)
    if len(versions)!=1:
        raise ValueError("Cohorts require the same pinned Scout revision")
    metrics.extend(design([r for r in all_rows if not r["identity_discrepancy"]]))
    write_tsv(root/"scores.tsv",metrics)
    write_tsv(root/"confusion.tsv",confusion)
    fields = ("case","cohort","accession","bioproject","identity_discrepancy","family","basis","compatibility","suitability",
              "pred_structured","pred_sra","pred_sra_suitability","pred_sra_group","pred_sra_status")
    comparisons = [{f:r[f] for f in fields} for r in all_rows]
    write_tsv(root/"comparison.tsv",comparisons)
    with (root/"identity_audit.tsv").open("w",newline="") as audit_file:
        audit_writer = csv.DictWriter(audit_file,fieldnames=fields[:5],delimiter="\t",lineterminator="\n")
        audit_writer.writeheader()
        audit_writer.writerows({k:r[k] for k in fields[:5]} for r in comparisons if r["identity_discrepancy"])
    audit = dict(cohorts=counts,independent_human_review="pending",distinct_projects=len(all_rows),
           scout_sha256=next(iter(versions)),score_code=sha(Path(__file__)),
           tables={k:sha(root/k) for k in ("comparison.tsv","scores.tsv","confusion.tsv","identity_audit.tsv")})
    (root/"summary.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(counts,indent=2)[:2400])
    for m in metrics:
        if m["subset"] in ("all","suitable","incompatible","compatible","predicted_suitable_within_ref_bulk") or m["endpoint"].startswith("design_against"):
            print(*(m[k] for k in ("cohort","method","endpoint","subset","match","n","percent","comparator_match","wins","losses")))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("additional",type=Path)
    parser.add_argument("root",type=Path)
    score(**vars(parser.parse_args()))
