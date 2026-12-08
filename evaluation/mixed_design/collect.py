"""Archive public GEO metadata only. Ranking is independent of predictions."""
from pathlib import Path
import hashlib,json,re,sys,time,requests
p=Path(sys.argv[1]); (p/'geo').mkdir(parents=True,exist_ok=True)
query='gse[ETYP] AND expression profiling by high throughput sequencing[DataSet Type]'
if not (p/'gds.json').exists():
 r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=dict(db='gds',term=query,retmode='json',retmax=150),timeout=40)
 r.raise_for_status();(p/'gds.json').write_bytes(r.content)
ids=json.loads((p/'gds.json').read_text())['esearchresult']['idlist']
def rank(x):return hashlib.sha256(('mixed-design-1|'+x).encode()).digest()
session=requests.Session()
def get(code):
 f=p/'geo'/(code+'.txt')
 if not f.exists():
  for attempt in range(3):
   try:
    time.sleep(.45)
    r=session.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc=code,targ='self',form='text',view='full'),timeout=35)
    r.raise_for_status()
    if not re.search(r'^\^(SERIES|SAMPLE) = '+code+r'\s',r.content.decode('utf8','replace'),re.M):raise ValueError('identity check failed')
    f.write_bytes(r.content);break
   except (requests.RequestException,ValueError):
    if attempt==2:raise
    time.sleep(2**attempt)
 return f.read_text(encoding='utf8',errors='replace')
rows=[];errors=[]
for gse in sorted(['GSE'+str(int(uid)-200000000) for uid in ids],key=rank):
 try:
  samples=re.findall(r'^!Series_sample_id = (GSM\d+)',get(gse),re.M)
  gsm=min(samples,key=rank)
  text=get(gsm)
  if gse not in re.findall(r'^!Sample_series_id = (GSE\d+)',text,re.M):raise ValueError('no reciprocal link')
  rows.append((gse,gsm,len(samples)));print(len(rows),gse,gsm,flush=True)
 except Exception as exc:errors.append((gse,str(exc)));print(gse,exc,flush=True)
 (p/'selected.json').write_text(json.dumps(dict(records=rows,errors=errors),indent=2))
 if len(rows)==50:break
