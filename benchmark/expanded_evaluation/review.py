"""Prepare label-free packets. Validate two complete submissions and queue conflicts for a third reader."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

FIELDS = ("compatibility","suitability","condition","control","treatment","time_point","replicate_status")
COLUMNS = ("case","reviewer_id",*FIELDS,"evidence_url","reason")


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    indexed={r["case"]:r for r in rows}
    if not indexed or "" in indexed or len(rows)!=len(indexed):
        raise ValueError(f"Missing or duplicate case in {path.name}")
    return indexed


def write(path,rows,fields):
    with path.open("x",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def packet(root,dest):
    dest.mkdir(parents=True,exist_ok=False)
    with (root/"identity_audit.tsv").open() as f:
        banned={r["case"] for r in csv.DictReader(f,delimiter="\t")}
    cases={}
    for name in ("additional","archive"):
        path=root/name/"review/cases.tsv"
        expected=json.loads((root/name/"freeze.json").read_text())["files"]["review/cases.tsv"]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError("Changed review manifest")
        panel=read(path)
        if cases.keys() & panel.keys():
            raise ValueError("Overlapping case keys")
        cases.update({k:r for k,r in panel.items() if k not in banned})
    allowed=("case","experiment","project","study","sample","geo_sample","source_url")
    write(dest/"cases.tsv",[cases[k] for k in sorted(cases)],allowed)
    for who in "AB":
        order=sorted(cases,key=lambda k:hashlib.sha256((who+k).encode()).digest())
        write(dest/f"review_{who}.tsv",[{"case":k} for k in order],COLUMNS)


def check(path,expected):
    rows=read(path)
    if set(rows)!=set(expected):
        raise ValueError(f"Case list mismatch in {path.name}")
    people=set()
    for k,r in rows.items():
        if set(r)!=set(COLUMNS) or any(not (v or "").strip() for v in r.values()):
            raise ValueError(f"Missing field or incomplete review for {k}")
        people.add(r["reviewer_id"].strip().casefold())
        if not r["evidence_url"].startswith(("https://","http://")):
            raise ValueError(f"Missing evidence link for {k}")
        if r["compatibility"] not in {"compatible","incompatible","unresolved"}:
            raise ValueError(f"Unknown compatibility code for {k}")
        valid=({"suitable","potentially_suitable","insufficient_information","unresolved"}
               if r["compatibility"]=="compatible" else {"out_of_scope"})
        if r["suitability"] not in valid:
            raise ValueError(f"Invalid suitability code for {k}")
    if len(people)!=1:
        raise ValueError(f"Expected one reviewer ID in {path.name}")
    return rows,people.pop()


def adjudicate(folder,third=None):
    cases=read(folder/"cases.tsv")
    a,one=check(folder/"review_A.tsv",cases)
    b,two=check(folder/"review_B.tsv",cases)
    if one==two:
        raise ValueError("Two distinct reviewer IDs required")
    def answers(r):
        return tuple(" ".join(r[f].casefold().split()) for f in FIELDS)
    disputed={k for k in cases if answers(a[k])!=answers(b[k])}
    if disputed and not third:
        write(folder/"review_C.tsv",[{"case":k} for k in sorted(disputed)],COLUMNS)
        print(len(disputed),"cases require a third review")
        return
    c={}
    if disputed:
        c,who=check(third,disputed)
        if who in (one,two):
            raise ValueError("Third reviewer must have a distinct ID")
    elif third:
        raise ValueError("No conflicts to resolve")
    decisions=[dict(case=k,decision="C" if k in c else "A+B",
                    **{f:c.get(k,a[k])[f] for f in FIELDS}) for k in sorted(cases)]
    write(folder/"decisions.tsv",decisions,("case","decision",*FIELDS))
    print(len(cases),"recorded decisions,",len(disputed),"disagreements. Verify authorship separately.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--prepare-from",type=Path)
    action.add_argument("--third",type=Path)
    args=parser.parse_args()
    if args.prepare_from:
        packet(args.prepare_from,args.folder)
    else:
        adjudicate(args.folder,args.third)
