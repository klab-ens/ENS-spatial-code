import csv,hashlib,json,sys,itertools as it,shutil
from pathlib import Path as P
import numpy as np,scipy,scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
o=P(__file__).resolve().parents[1];d=o.parent/'GSE303705_MEN_NEN_v1.5';m=d/'04_Master_Datasets';a=d/'05_Analysis';inputs={}
def inp(p):
 inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def read(p):return list(csv.DictReader(inp(p).open()))
def save(name,rows):
 with (o/(name+'.csv')).open('x') as h:
  w=csv.DictWriter(h,rows[0]);w.writeheader();w.writerows(rows)
C=read(m/'Cellular_masks.csv');genes=[r['gene'] for r in read(m/'Features.csv')];X=sp.load_npz(inp(m/'Nuclei_by_gene.npz'))
samples=read(a/'MEN/samples.csv');mice=[s['mouse'] for s in samples];co=['D0','D1+D2','D3','D5']
sig=next(r['genes'].split() for r in read(a/'coverage.csv') if r['cell']=='MEN' and r['set']=='interferon')
full=inp(d/'code/models/sets.R').read_text().split("interferon='")[1].split("'")[0].split()
missing=[g for g in full if g not in genes];allg=[g for g in full if g in genes]
panel='Dcn Aebp1 Wnt5a C3 Gas6 Fmo2 Bcam'.split();assert all(genes.count(g)==1 for g in panel+allg)
assert len(set(r['source_uid'] for r in C))==len(C)==X.shape[0]
A=[]
for i,r in enumerate(C):
 if r['conditional_call']!='MEN':continue
 assert r['source_uid'].startswith(r['array']+':') and r['animal']=='Mouse_'+r['mouse'][1:] and X[i].sum()==int(r['UMIs'])
 v={g:int(X[i,genes.index(g)]) for g in panel+allg}
 assert all(v[g]==int(r[g]) for g in panel) and sum(v[g]>0 for g in panel)>=2
 A.append(dict(**{k:r[k] for k in ['mouse','animal','array','cohort','day','region','mask','source_uid']},UMIs=int(r['UMIs']),eligible=r['mouse'] in mice,target=v['Dcn']==0 and v['Gas6']>0,independent_C3=sum(v[g]>0 for g in panel if g!='C3')>=2,IFN6=sum(v[g] for g in sig),IFN_no_B2m=sum(v[g] for g in sig if g!='B2m'),IFN_all=sum(v[g] for g in allg),**v))
save('masks',A);B=[r for r in A if r['eligible']]
for s in samples:
 l=[r for r in B if r['mouse']==s['mouse']];assert len(l)==int(s['n']) and sum(r['UMIs'] for r in l)==int(s['umis']) and all(r['array']==s['array'] and r['day']==s['day'] for r in l)
def split(L):return [r for r in L if r['target']],[r for r in L if not r['target']]
def pos(l,g):return sum(r[g]>0 for r in l)
def rate(l,g):return pos(l,g)/len(l) if l else np.nan
def stats(l):
 t,b=split(l)
 return dict(n=len(l),target=len(t),pct=100*len(t)/len(l),other=len(b),**{g+str(i):pos(u,g) for g in ['C3','IFN6','IFN_all'] for i,u in enumerate([t,b])})
M=[dict(mouse=s['mouse'],cohort=s['group'],array=s['array'],**stats([r for r in B if r['mouse']==s['mouse']])) for s in samples]
save('per_mouse',M)
S=[]
for scope,l in [('eligible',B),('all',A)]:
 for c in co+['total']:
  w=[r for r in l if c=='total' or r['cohort']==c];f=set(r['mouse'] for r in w)
  S.append(dict(scope=scope,cohort=c,**stats(w),mouse_mean=np.mean([stats([r for r in w if r['mouse']==k])['pct'] for k in sorted(f)])))
save('cohorts',S)
def trend(L):
 blocks=[]
 for arr in sorted(set(r['array'] for r in L)):
  w=[r for r in L if r['array']==arr];y=np.array([r['pct'] for r in w]);x=np.array([co.index(r['cohort']) for r in w]);x=x-x.mean()
  blocks.append((x@x,np.array([x@v for v in it.permutations(y)])))
 vals=np.array([sum(v) for v in it.product(*(b[1] for b in blocks))])/sum(b[0] for b in blocks)
 return dict(slope=vals[0],two_sided_P=np.mean(abs(vals)>=abs(vals[0])-1e-9),permutations=len(vals))
print('trend',trend(M),'without M14',trend([r for r in M if r['mouse']!='M14']))
compar=[];pairs=[]
for mode in ['main','omit_C3_from_rule','without_M14','Gas6_positive_only','depth_matched']:
 groups=[]
 for k in mice:
  l=[r for r in B if r['mouse']==k]
  if mode=='omit_C3_from_rule':l=[r for r in l if r['independent_C3']]
  if mode=='without_M14' and k=='M14':continue
  if mode=='Gas6_positive_only':l=[r for r in l if r['Gas6']]
  t,b=split(l)
  if not t or not b:continue
  if mode=='depth_matched':
   log=lambda u:np.log([r['UMIs'] for r in u])
   i,j=linear_sum_assignment(abs(log(t)[:,None]-log(b)))
   t=[t[q] for q in i];b=[b[q] for q in j]
   pairs.extend(dict(mouse=k,target=x['source_uid'],other=y['source_uid'],target_UMIs=x['UMIs'],other_UMIs=y['UMIs']) for x,y in zip(t,b))
  groups.append((t,b))
 for g in ['C3','IFN6','IFN_no_B2m','IFN_all']+sig:
  t,b=[sum(l,[]) for l in zip(*groups)]
  dif=np.array([rate(x,g)-rate(y,g) for x,y in groups])
  perm=np.array(list(it.product([-1,1],repeat=len(dif))))@dif
  compar.append(dict(mode=mode,gene=g,mice=len(dif),target_positive=pos(t,g),target_n=len(t),other_positive=pos(b,g),other_n=len(b),mean_mouse_difference_pp=100*dif.mean(),two_sided_sign_flip_P=np.mean(abs(perm)>=abs(dif.sum())-1e-9),target_UMIs=sum(r[g] for r in t),other_UMIs=sum(r[g] for r in b)))
save('comparisons',compar);save('depth_pairs',pairs)
print('missing',missing,'median UMI',[np.median([r['UMIs'] for r in l]) for l in split(B)])
(o/'config.json').write_text(json.dumps(dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,inputs=inputs,primary=sig,missing=missing,trend=trend(M),omit_M14=trend([r for r in M if r['mouse']!='M14'])),indent=2))
