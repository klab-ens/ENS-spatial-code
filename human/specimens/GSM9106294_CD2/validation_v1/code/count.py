from pathlib import Path
import pandas as pd,numpy as np, scipy.sparse as sp,scipy.io as io, h5py,gzip,json
from threadpoolctl import threadpool_limits
root=Path('../../../shared')
out=next((root/'native_v1').glob('GSM9106294-*/native_counts/outs'))
prefix=str(root/'HE_review_v1/inputs/GSM9106294_CD2_')
m=h5py.File(out/'raw_feature_bc_matrix_h5.h5')['matrix']
g=pd.read_csv(prefix+'features.tsv.gz',sep='\t',header=None)
ids=pd.Index(m['features/id'][:].astype(str))
ix=ids.get_indexer(g[0]); assert min(ix)>=0 and g[0].is_unique and ids.is_unique
b=pd.read_csv(prefix+'barcodes.tsv.gz',header=None)[0]
p=pd.read_csv(prefix+'tissue_positions.csv.gz',index_col=0)
assert b.is_unique and p.index.is_unique and set(b)==set(p.index[p.in_tissue==1])
assert all(t==f's_008um_{r:05}_{c:05}-1' for t,r,c in zip(p.index,p.array_row,p.array_col))
t=p.loc[b];r=t.array_row.values;c=t.array_col.values
assert len(p)==838**2
lookup=np.full((838,838),-1,dtype=np.int32);lookup[r,c]=np.arange(len(b))
assert tuple(m['shape'][:])==(len(ids),3350**2)
for i in range(0,3350,50):
 actual=m['barcodes'][i*3350:(i+50)*3350]
 expected=np.array([f's_002um_{j:05}_{k:05}-1' for j in range(i,i+50) for k in range(3350)],dtype=actual.dtype)
 assert np.array_equal(actual,expected)
print('verified grid',flush=True)
u=m['data'][:];assert u.dtype.kind in 'iu' and u.min()>=0
n=sp.csc_matrix((u.astype('i'),m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:]))
n.check_format(full_check=True)
del u
j=lookup[np.arange(3350)[:,None]//4,np.arange(3350)[None,:]//4].ravel()
use=np.flatnonzero(j>=0)
a=sp.csr_matrix((np.ones(len(use),'i'),(use,j[use])),shape=(len(j),len(b)))
z=n@a
x=z[ix].tocsc();x.eliminate_zeros()
print('aggregated',x.sum(),flush=True)
sp.save_npz('native_8um.npz',x,compressed=False)
with threadpool_limits(limits=4): y=io.mmread(prefix+'matrix.mtx.gz').tocsc()
assert x.shape==y.shape and y.data.min()>=0 and y.dtype.kind in 'iu'
d=x-y;d.eliminate_zeros()
for axis,label,df in [(0,'bins',t.copy()),(1,'genes',g.rename(columns={0:'id',1:'symbol',2:'type'}))]:
 for name,mat in [('published',y),('native',x),('delta',d),('absolute',abs(d))]:df[name]=np.asarray(mat.sum(axis)).ravel()
 df['changed']=d.getnnz(axis=axis)
 df.to_csv(label+'.csv.gz',index=axis==0)
 print(label,'exact profile',sum(df.changed==0),'equal totals',sum(df.delta==0),'corr',df.published.corr(df.native),flush=True)
union=x.maximum(y).nnz
stats=dict(features=len(ix),extra_native=len(ids)-len(ix),bins=len(b),outside=len(p)-len(b),partial=sum((r==837)|(c==837)),raw=n.sum(),all_features_inside=z.sum(),native=x.sum(),published=y.sum(),delta=d.sum(),abs_delta=abs(d).sum(),entries=x.shape[0]*x.shape[1],union=union,mismatch=d.nnz,positive=sum(d.data>0),negative=sum(d.data<0),max_abs=abs(d).max())
print(stats)
Path('stats.json').write_text(json.dumps(stats,default=int,indent=2))
sp.save_npz('differences.npz',d)
