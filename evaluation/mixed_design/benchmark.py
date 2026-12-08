"""Replay the fixed SRA/GEO sample-design panel against a local Scout checkout."""
import argparse,csv,json,sys
from pathlib import Path
from unittest.mock import patch
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('data',type=Path)
parser.add_argument('output',type=Path)
parser.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[2])
args=parser.parse_args()
root=args.repo.resolve(); data=args.data.resolve();out=args.output.resolve()
out.mkdir(exist_ok=True,parents=True)
bench=root/'tests/benchmark'
sys.path[:0]=[str(root),str(bench)]
from evaluate_v6 import canonical
from rnaseq_nav.discovery.dataset_discovery import DatasetDiscovery
from rnaseq_nav.intelligence.sample_evidence import build_sample_design_evidence
fields=['condition','control','treatment','time_point','replicate_status']
def read(path):
 with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
 if not rows:
  rows_header=['repository','accession','sample','field','expected','observed','match','evidence','source','error']
 else:rows_header=list(rows[0])
 with (out/name).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows_header,delimiter='\t');w.writeheader();w.writerows(rows)
def sra():
 import run_five_field_panel as runner
 params=[str(bench/'run_five_field_panel.py'),str(bench/'v6/v6_snapshot.zip'),str(bench/'five_fields/source.tsv'),str(bench/'five_fields/reference.tsv'),str(out/'sra.tsv')]
 with patch.object(DatasetDiscovery,'fetch_linked_geo_assay_context',return_value=None),patch.object(sys,'argv',params):
  runner.main()
 return [dict(repository='SRA',accession=r['accession'],sample='',field=r['field'],expected=r['expected'],observed=r['observed'],match=int(r['match']),evidence=r['evidence'],source=r['source'],error=r['error']) for r in read(out/'sra.tsv')]
def geo():
 refs=read(data/'geo_reference.tsv')
 selected=json.loads((data/'selected.json').read_text())['records']
 assert [(r['accession'],r['sample']) for r in refs]==[(g,s) for g,s,n in selected]
 nav=DatasetDiscovery(email=None)
 def get(code):return (data/'geo'/(code+'.txt')).read_text(encoding='utf8',errors='replace')
 result=[]
 for r in refs:
  g,s=r['accession'],r['sample'];error=''
  try:
   assert s in nav.geo_parser.sample_accessions(get(g))
   # Restrict the sample list only, leaving both deposited records intact.
   with patch.object(nav.geo_client,'fetch',side_effect=get),patch.object(nav.geo_parser,'sample_accessions',return_value=[s]):
    study=nav.fetch_geo_study(g,max_samples=1,resolve_sra=False)
   records=study['study_experiments']
   assert len(records)==1 and records[0].sample_accession==s
   row=build_sample_design_evidence(records)[0]
  except Exception as exc:
   error=repr(exc);row={}
  for field in fields:
   expected=r[field];observed=row.get(field,'') or ''
   same=not observed.strip() if expected=='[absent]' else canonical('experimental_design',field,expected)==canonical('experimental_design',field,observed)
   result.append(dict(repository='GEO',accession=g,sample=s,field=field,expected=expected,observed=observed,match=int(not error and same),evidence=r['note'],source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+s,error=error))
 return result
rows=sra()+geo()
assert len(rows)==500 and len(set((r['accession'],r['field']) for r in rows))==500
write('comparisons.tsv',rows)
write('disagreements.tsv',[r for r in rows if not r['match']])
stats=[]
for source in ['SRA','GEO','Combined']:
 group=[r for r in rows if source=='Combined' or r['repository']==source]
 ids=set(r['accession'] for r in group)
 for field in fields+['All fields pooled','Complete records']:
  values=[r for r in group if r['field']==field or field not in fields]
  specific=[r for r in values if r['expected'].casefold() not in {'[absent]','uncertain','not established'}]
  n=len(values);m=sum(r['match'] for r in values)
  a=sum(r['match'] for r in specific);b=len(specific)
  if field=='Complete records':
   n=len(ids);m=n-len(set(r['accession'] for r in group if not r['match']));a=b=''
  stats.append(dict(source=source,field=field,matched=m,total=n,percent=round(100*m/n,1),specific_matches=a,specific_total=b))
 print(source,[(r['field'],r['matched'],r['total']) for r in stats if r['source']==source])
write('scores.tsv',stats)
print('Failed records:',sorted(set(r['accession'] for r in rows if r['error'])))
