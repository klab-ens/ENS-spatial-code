import sys,csv,hashlib,json,numpy as np,scipy.sparse as sp
from pathlib import Path as P
base=P(sys.argv[1]);dest=P(sys.argv[2])
m=base/'04_Master_Datasets'
def table(k):return list(csv.DictReader((m/(k+'.csv')).open()))
cells=table('Cellular_masks');f=table('Features');mice=table('Processed_mice');X=sp.load_npz(m/'Nuclei_by_gene.npz')
assert X.shape==(len(cells),len(f)) and len({x['source_uid'] for x in cells})==len(cells) and X.dtype.kind in 'iu' and X.data.min()>=0
assert len(set(x['feature_id'] for x in f))==len(f)
genes=[x['gene'] for x in f];panel='Dcn Aebp1 Wnt5a C3 Gas6 Fmo2 Bcam'.split()
ix=[genes.index(x) for x in panel];assert all(genes.count(x)==1 for x in panel)
meta={a['mouse']:a for a in mice};assert len(meta)==len(mice)
for i,z in enumerate(cells):
 a=meta[z['mouse']];n=X[i,ix].count_nonzero()
 assert all(z[k]==a[k] for k in ['animal','array','day','cohort']) and z['source_uid'].startswith(z['array']+':') and z['conditional_call']==('MEN' if n>1 else 'NEN' if n==0 else 'one_marker_unclassified') and int(z['UMIs'])==X[i].sum()
dest.mkdir()
(dest/'inputs.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in m.iterdir() if p.is_file()},indent=2))
for typ in ['MEN','NEN']:
 data=[];s=[];d=dest/typ;d.mkdir()
 for a in mice:
  if "--pre-D5" in sys.argv and a["day"]=="D5":continue
  ids=[i for i,z in enumerate(cells) if z['mouse']==a['mouse'] and z['conditional_call']==typ]
  assert len(ids)==int(a[typ])
  if len(ids)<2:continue
  v=X[ids].sum(0).A1;data.append(v);s.append([a['mouse'],a['cohort'],a['day'],a['array'],len(ids),v.sum()])
 with (d/'samples.csv').open('x') as h:
  w=csv.writer(h);w.writerow(['mouse','group','day','array','n','umis']);w.writerows(s)
 with (d/'counts.csv').open('x') as h:
  w=csv.writer(h);w.writerow(['feature_id','gene']+[x[0] for x in s]);w.writerows([[x['feature_id'],x['gene'],*r] for x,r in zip(f,np.array(data).T)])
