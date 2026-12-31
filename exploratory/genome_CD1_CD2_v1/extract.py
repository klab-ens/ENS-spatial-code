import numpy as np,pandas as pd,scipy.sparse as sp,h5py
from pathlib import Path
shared=Path('../../../../shared')
ft=pd.read_csv('../features.csv',keep_default_na=False);assert ft.id.is_unique
core='DCN AEBP1 GAS6 C3 WNT5A FMO2 BCAM'.split()
masks=[];out=[];pub=[]
for cd,base in [('CD1',Path('..')),('CD2',Path('../../../GSM9106294_CD2/CD2_final_v1'))]:
 pub.append(set(pd.read_csv(next((shared/'HE_review_v1/inputs').glob('*'+cd+'_features.tsv.gz')),sep='\t',header=None)[0]))
 p=pd.read_csv(base/'positions.csv.gz')
 assert p.barcode.is_unique
 if cd=='CD1':mat=sp.load_npz(base/'sites_by_gene.npz')
 else:
  h=h5py.File(next((shared/'native_v1').glob('GSM9106294-*/native_counts/outs/*.h5')))['matrix']
  assert np.array_equal(ft.id,h['features/id'][:].astype(str))
  ix=(p.array_row*3350+p.array_col).values
  assert np.array_equal(h['barcodes'][np.sort(ix)].astype(str)[np.argsort(np.argsort(ix))],p.barcode)
  mat=sp.csc_matrix((h['data'][:],h['indices'][:],h['indptr'][:]),shape=tuple(h['shape'][:]))[:,ix].T
 assert np.array_equal(mat.sum(axis=1).A1,p.all_genes)
 t=pd.read_csv(base/'combined.csv',index_col='ID');assert (t.primary>0).all()
 info=t[['all_genes','primary']].copy();info['group']=np.where(t[core].sum(axis=1)>0,'Positive','Negative');info['cd']=cd;info['roi']=info.index.str.rsplit('-',n=1).str[0]
 masks.append(info)
 zone={}
 for z in ['inside','outer','combined']:
  j=np.flatnonzero((p.zone==z)|(z=='combined'))
  a=sp.csr_matrix((np.ones(len(j),int),(t.index.get_indexer(p.ID.iloc[j]),j)),shape=(len(t),len(p)))
  w=zone[z]=(a@mat).toarray()
  ref=pd.read_csv(base/(z+'.csv'),index_col='ID').loc[t.index]
  assert np.array_equal(w.sum(1),ref.all_genes)
  for gene in ref.columns[2:]:assert np.array_equal(w[:,ft.symbol==gene].ravel(),ref[gene])
 assert np.array_equal(zone['inside']+zone['outer'],zone['combined'])
 out.append(zone)
assert pub[0]==pub[1] and pub[0]<=set(ft.id)
ft['published']=ft.id.isin(pub[0]);ft['defining']=ft.symbol.isin(core);ft.to_csv('genes.csv',index=False)
meta=pd.concat(masks);meta.to_csv('masks.csv')
print(meta.groupby(['group','cd']).agg({'all_genes':['sum','mean','min','max','size'],'roi':'nunique'}))
for z in zone:
 w=np.vstack([o[z] for o in out]);sp.save_npz(z+'.npz',sp.csr_matrix(w))
 print(z,w.sum(),w[:,~ft.published].sum(),(w.sum(0)>0).sum())
