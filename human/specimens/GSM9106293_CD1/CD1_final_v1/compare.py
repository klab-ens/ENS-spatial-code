from pathlib import Path
import pandas as pd,numpy as np,scipy.sparse as sp,h5py
lib=Path('../../../shared/CD2_mouse_markers_v1')
mp=pd.read_csv(lib/'mapping.csv')
good=mp[mp.comparable];genes=good.human.tolist();pub=good[~good.source.isin(['additional','neuronal'])].human.tolist()
assert len(pub)==71
nine='DCN AEBP1 GAS6 C3 WNT5A FMO2 BCAM GPX3 IGFBP7'.split()
primary=genes[-7:];panels={'Seven core':nine[:7],'Nine markers':nine,'Published 71':pub}
summary=[];sites=[];tables={};zones=['inside','outer','combined']
for cd,base in [('CD1',Path('.')),('CD2',Path('../../GSM9106294_CD2/CD2_final_v1'))]:
 p=pd.read_csv(base/'positions.csv.gz')
 if cd=='CD1':
  mat=sp.load_npz('sites_by_gene.npz');ft=pd.read_csv('features.csv')
 else:
  h=h5py.File(next(Path('../../../shared/native_v1').glob('GSM9106294-*/native_counts/outs/*.h5')))['matrix']
  ix=(p.array_row*3350+p.array_col).values
  assert np.array_equal(h['barcodes'][np.sort(ix)].astype(str)[np.argsort(np.argsort(ix))],p.barcode)
  mat=sp.csc_matrix((h['data'][:],h['indices'][:],h['indptr'][:]),shape=tuple(h['shape'][:]))[:,ix].T
  ft=pd.DataFrame(dict(symbol=h['features/name'][:].astype(str),id=h['features/id'][:].astype(str)))
 assert np.array_equal(mat.sum(axis=1).A1,p.all_genes)
 targets=pd.read_csv(next(Path('../../../shared/HE_review_v1/inputs').glob('*'+cd+'_features.tsv.gz')),sep='\t',header=None)
 assert set(good.human_id)<=set(targets[0])
 ix=pd.Index(ft.id).get_indexer(good.human_id);assert min(ix)>=0 and ft.symbol.iloc[ix].tolist()==genes
 q=pd.DataFrame(mat[:,ix].toarray(),columns=genes)
 assert np.array_equal(q[nine+primary],p[nine+primary])
 p[genes]=q
 s=p[(p.primary>0)&(p[nine].sum(axis=1)>0)].copy();s.insert(0,'Specimen',cd);sites.append(s[['Specimen','ID','zone','barcode','distance_um']+nine+primary])
 for zone in zones:
  r=p if zone=='combined' else p[p.zone==zone]
  ref=pd.read_csv(base/(zone+'.csv'),index_col='ID')
  t=r.groupby('ID')[['all_genes','primary']+genes].sum().reindex(ref.index,fill_value=0)
  assert np.array_equal(t[ref.columns],ref)
  if cd=='CD2':
   saved=pd.read_csv(lib/('human_'+('total' if zone=='combined' else zone)+'.csv'),index_col='ID')
   assert np.array_equal(saved.loc[t.index,genes],t[genes])
  tables[cd+' '+zone]=t.reset_index()
  total=t.all_genes.sum()
  for gene,keys in list(panels.items())+[(g,[g]) for g in genes]:
   a=t[keys].sum(axis=1);same=r[(r.primary>0)&(r[keys].sum(axis=1)>0)]
   summary.append([zone,gene,cd,len(t),total,a.sum(),(a>0).sum(),100*(a>0).mean(),10000*a.sum()/total,((a>0)&(t.primary>0)).sum(),same.ID.nunique()])
z=pd.DataFrame(summary,columns='zone marker specimen masks all_UMIs UMIs positive pct_positive per_10k with_primary shared_site_masks'.split())
z.to_csv('comparison.csv',index=False)
tables['Panel summary']=z[z.marker.isin(panels)]
print(tables['Panel summary'].to_string(index=False))
for zone in zones:
 a=z[z.zone==zone].set_index(['marker','specimen']).unstack()
 a.columns=['_'.join(i) for i in a.columns]
 tables[zone]=a.loc[list(panels)+nine+[i for i in pub if i not in nine]+primary].reset_index()
 print(zone,a.loc[nine+['CLU','LGALS1','ANXA1','C1R'],['UMIs_CD1','UMIs_CD2','per_10k_CD1','per_10k_CD2']].round(2))
tables['Shared sites']=pd.concat(sites);tables['Shared sites'].to_csv('shared_sites.csv',index=False)
tables['Mapping']=mp
for k,t in tables.items():t.to_csv(k.replace(' ','_')+'_table.csv',index=False)
