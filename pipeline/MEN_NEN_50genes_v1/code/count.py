import csv,json,hashlib,sys,numpy as np,scipy,scipy.sparse as sp
from pathlib import Path as P
o=P(__file__).resolve().parents[1];d=o.parent/'GSE303705_MEN_NEN_v1.5';m=d/'04_Master_Datasets';inputs={}
def inp(p):
 inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def read(p):return list(csv.DictReader(inp(p).open()))
def save(k,l):
 with (o/(k+'.csv')).open('x') as h:
  w=csv.DictWriter(h,l[0]);w.writeheader();w.writerows(l)
C=read(m/'Cellular_masks.csv');F=read(m/'Features.csv');X=sp.load_npz(inp(m/'Nuclei_by_gene.npz'))
genes=inp(o/'genes.txt').read_text().split();panel='Dcn Aebp1 Wnt5a C3 Gas6 Fmo2 Bcam'.split()
names=[f['gene'] for f in F];assert len(set(genes))==50 and all(names.count(g)==1 for g in genes)
assert len(C)==len(set(r['source_uid'] for r in C))==X.shape[0] and np.array_equal(X.sum(1).A1,[int(r['UMIs']) for r in C])
for r in C:assert r['source_uid'].startswith(r['array']+':') and r['animal']=='Mouse_'+r['mouse'][1:] and r['conditional_call']==('MEN' if int(r['distinct_MEN'])>=2 else 'NEN' if int(r['distinct_MEN'])==0 else 'one_marker_unclassified')
samples=read(d/'05_Analysis/MEN/samples.csv');paired=[s['mouse'] for s in samples];assert set(paired)<=set(s['mouse'] for s in read(d/'05_Analysis/NEN/samples.csv'))
data=[];counts=[];ids=[];co=['D0','D1+D2','D3','D5'];mice=list(dict.fromkeys(r['mouse'] for r in C))
for scope in ['All']+co+mice:
 for typ in ['MEN','NEN']:
  idx=[i for i,r in enumerate(C) if r['conditional_call']==typ and scope in ['All',r['mouse'],r['cohort']]]
  if not idx:continue
  Y=X[idx];lib=int(Y.sum());s=C[idx[0]]
  if scope in paired:
   assert len(idx)>=2;counts.append(Y.sum(0).A1);ids.append(scope+'_'+typ)
  for g in genes:
   j=names.index(g);v=Y[:,j].toarray().ravel()
   data.append(dict(scope=scope,group=typ,gene=g,feature_id=F[j]['feature_id'],classifier=g in panel,n=len(idx),positive=int(sum(v>0)),pct=100*np.mean(v>0),UMIs=int(v.sum()),library=lib,CPM=v.sum()*1e6/lib))
save('expression',data)
with (o/'counts.csv').open('x') as h:
 w=csv.writer(h);w.writerow(['id','gene',*ids]);w.writerows([[f['feature_id'],f['gene'],*v] for f,v in zip(F,np.array(counts).T)])
(o/'config.json').write_text(json.dumps(dict(inputs=inputs,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,paired=paired,mice=mice,panel=panel),indent=2))
