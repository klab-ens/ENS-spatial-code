from pathlib import Path
import json,numpy as np,pandas as pd,h5py,scipy.sparse as sp,shapely as sh
from shapely.geometry import shape
R=Path(__import__('os').environ['MOUSE_INPUTS'])
M=R/'04_Master_Datasets';C=Path('../../specimens/GSM9106294_CD2/CD2_final_v1')
g=pd.read_csv(R/'MEN/published.csv')
names=list(g.gene)+['Gas6','Igfbp7']
core='Dcn Aebp1 Gas6 C3 Wnt5a Fmo2 Bcam'.split()
neur='Elavl2 Elavl3 Elavl4 Phox2b Prph Snap25 Stmn2'.split()
q=names+neur
hum=[n.upper() if n!='C1ra' else 'C1R' for n in q]
mf=pd.read_csv(M/'Features.csv');mc=pd.read_csv(M/'Cellular_masks.csv').set_index('source_uid')
mx=sp.load_npz(M/'Nuclei_by_gene.npz').tocsr()
assert (mx.sum(axis=1).A1==mc.UMIs).all()
mids=[mf[mf.gene==x].index.item() for x in q]
assert list(mf.feature_id.iloc[mids[:73]])==list(g.feature_id)
mp=Path.home()/'software/spaceranger-4.1.0/probe_sets'
def panel(org):
 f=pd.read_csv(next(mp.glob('Visium_'+org+'*v2.0*')),comment='#');return set(f[f.included].gene_id)
pm=panel('Mouse');ph=panel('Human')
pub=pd.read_csv(next(Path('../HE_review_v1/inputs').glob('*CD2_features.tsv.gz')),sep='\t',header=None)
assert ph==set(pub[0])
raw=next(Path('../native_v1').glob('GSM9106294-*/native_counts/outs/*.h5'))
h=h5py.File(raw)['matrix'];hf=pd.DataFrame({c:h['features/'+c][:].astype(str) for c in ['id','name']})
print('not shared',[(x,y,mf.feature_id.iloc[i] in pm,y in set(pub[1])) for x,y,i in zip(q,hum,mids) if mf.feature_id.iloc[i] not in pm or y not in set(pub[1])])
hids=[hf[hf.name==x].index.item() if x in set(hf.name) else -1 for x in hum]
use=[mf.feature_id.iloc[i] in pm and j>=0 and hf.id[j] in ph for i,j in zip(mids,hids)]
print('excluded',[(x,y) for x,y,u in zip(q,hum,use) if not u])
mapping=pd.DataFrame(dict(mouse=q,human=hum,mouse_id=mf.feature_id.iloc[mids].values,human_id=[hf.id[i] if i>=0 else '' for i in hids],comparable=use,source=list(g.age)+['additional']*2+['neuronal']*7))
mapping.to_csv('mapping.csv',index=False)
hp=pd.read_csv(C/'positions.csv.gz')
idx=hp.array_row*3350+hp.array_col
assert hp.barcode.tolist()==h['barcodes'][np.sort(idx)].astype(str)[np.argsort(np.argsort(idx))].tolist()
mat=sp.csc_matrix((h['data'][:],h['indices'][:],h['indptr'][:]),shape=tuple(h['shape'][:]))[:,idx.values]
assert (mat.sum(axis=0).A1==hp.all_genes).all()
hc=pd.DataFrame(mat[np.maximum(0,hids)].toarray().T,columns=q);hc['UMIs']=hp.all_genes
for x in core+neur+['Gpx3','Igfbp7']: assert (hc[x]==hp[x.upper()]).all()
hc['ID']=hp.ID
hc['zone']=hp.zone
D=hc.groupby(['ID','zone'])[q+['UMIs']].sum()
cp=hc.groupby('ID')[q+['UMIs']].sum()
assert len(cp)==134 and cp.UMIs.sum()==71611 and (cp[neur].sum(axis=1)>0).all()
inside=D.xs('inside',level=1).reindex(cp.index,fill_value=0)
ms=pd.DataFrame(mx[:,mids].toarray(),index=mc.index,columns=q);ms['UMIs']=mc.UMIs
assert (ms[core]==mc[core]).all().all()
shapes={k:shape(v) for z in json.load(open(R/'geometry.json')) for k,v in z['accepted'].items()}
pos=pd.read_csv(M/'All_positions.csv').query("reason=='accepted'").set_index('position')
assert pos.index.is_unique
inner=sh.covers([shapes[k] for k in pos.owner],sh.points(pos.x_px,pos.y_px))
tx=pd.read_parquet(M/'Master_Spatial_Transcripts.parquet',columns=['position','owner','raw_UMIs','feature_id'])
tx=tx[tx.position.isin(pos.index[inner])].copy()
tx['gene']=tx.feature_id.map(dict(zip(mapping.mouse_id,q)))
mi=tx.groupby(['owner','gene']).raw_UMIs.sum().unstack().reindex(index=mc.index,columns=q).fillna(0).astype(int)
mi['UMIs']=tx.groupby('owner').raw_UMIs.sum().reindex(mc.index,fill_value=0)
assert (mi<=ms).all().all()
for label,df,inm in [('human',cp,inside),('mice',ms,mi)]:
 for zone,frame in [('total',df),('inside',inm),('outer',df-inm)]:
  frame=frame.copy()
  for x,ok in zip(q,use):
   if not ok:frame[x]=np.nan
  if label=='human':frame=frame.rename(columns=dict(zip(q,hum)))
  else:frame=mc[['mouse','day','cohort']].join(frame)
  frame.to_csv(label+'_'+zone+'.csv')
def two(x):return (x[core]>0).sum(axis=1)>=2
def positive(x):return x[neur].sum(axis=1)>0
print('masks by mouse',mc[positive(ms)].groupby('mouse').size().to_dict(),two(cp).sum(),(positive(ms)&two(ms)).sum())
rows=[]
for sel,hh,mm in [('Neuronal',positive(cp),positive(ms)),('TwoCore',two(cp),positive(ms)&two(ms)),('InsideNeuronal',positive(inside),positive(mi)),('OriginalMouseMEN',two(cp),two(ms))]:
 for species,groups,df,inm in [('CD2',{'CD2':hh},cp,inside),('Mouse',{**{'All':mm},**{c:mm&(mc.cohort==c) for c in mc.cohort.unique()},**{c:mm&(mc.mouse==c) for c in mc.mouse.unique()}},ms,mi)]:
  for grp,ix in groups.items():
   for zone,mx1 in [('combined',df),('inside',inm),('outer',df-inm)]:
    z=mx1.loc[ix];n=len(z);lib=z.UMIs.sum()
    if not n or not lib:continue
    count=z.sum();det=(z>0).sum()
    for x,y,ok in zip(names,hum,use):
     if ok:rows.append([sel,grp,zone,y,n,lib,count[x],det[x],count[x]/n,count[x]*1e6/lib,100*det[x]/n])
res=pd.DataFrame(rows,columns='selection group zone gene masks library UMI detected UMI_per_mask CPM percent'.split())
res.to_csv('all_groups.csv',index=False)
for sel in res.selection.unique():
 for zone in ['combined','inside','outer']:
  a=res[(res.selection==sel)&(res.zone==zone)]
  v=pd.concat([a[a.group==c].set_index('gene').iloc[:,3:].add_prefix(c+'_') for c in ['CD2','All','D0','D1+D2','D3','D5']],axis=1)
  for k in ['CPM','UMI_per_mask','percent']:
   v['ratio_'+k]=v['CD2_'+k]/v['All_'+k].replace(0,np.nan)
   v['higher_'+k]=v['CD2_'+k]>v['All_'+k]
   mice=a[a.group.str.startswith('M')].pivot(index='gene',columns='group',values=k)
   v['mouse_median_'+k]=mice.median(axis=1)
   v['mice_below_'+k]=mice.lt(v['CD2_'+k],axis=0).sum(axis=1)
  v['higher_each_cohort_CPM']=v.CD2_CPM>v[['D0_CPM','D1+D2_CPM','D3_CPM','D5_CPM']].max(axis=1)
  v.sort_values('CD2_UMI',ascending=False).to_csv(sel+'_'+zone+'.csv')
