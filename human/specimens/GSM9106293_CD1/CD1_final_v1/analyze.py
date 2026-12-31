from pathlib import Path
import numpy as np,pandas as pd,shapely as sh,h5py,json,hashlib,sys
from shapely.geometry import shape
import scipy.sparse as sp
base=Path('../cellular_v1')
rev=base/'primary39_v1/review_1798677052383'
doc=json.load(open(rev/'review.geojson'))
assert doc['sample']=='GSM9106293' and doc['radius_um']==3 and doc['boundary_sha256']==hashlib.sha256((base/'CD1-approved.geojson').read_bytes()).hexdigest()
D=json.load(open(base/'cells.json'));u=D['um']
audit=pd.read_csv(rev/'preview.csv',index_col='ID')
f={x['properties']['id']:x for x in doc['features']}
assert len(f)==len(doc['features']) and all(v['properties']['status'] in ('Accept','Reject') for v in f.values())
doc['features']=[x for x in doc['features'] if x['properties']['status']=='Accept']
assert len(doc['features'])==len(audit)>0
raw=next(Path('../../../shared/native_v1').glob('GSM9106293-*/native_counts/outs/*.h5'))
m=h5py.File(raw)['matrix'];ptr=m['indptr'][:]
H=np.loadtxt('../validation_v1/grid_to_hires.txt')
names=m['features/name'][:].astype(str)
genes='DCN AEBP1 GAS6 C3 WNT5A FMO2 BCAM GPX3 IGFBP7'.split()
primary=D['genes'][:7];markers=genes+primary
assert all(sum(names==x)==1 for x in markers)
assert markers[9:]==['ELAVL2','ELAVL3','ELAVL4','PHOX2B','PRPH','SNAP25','STMN2']
col=[int(np.flatnonzero(names==x)[0]) for x in markers]
rows=[]
for r in D['roi']:
 if r['coverage']!=100:continue
 p=sh.Polygon(r['poly']);dx=r['dx']/u;dy=r['dy']/u
 ids=[r['id']+'-'+str(q['id']) for q in r['cells']]
 masks=[shape(f[k]["geometry"]) if k in f else sh.Polygon(q["p"]) for k,q in zip(ids,r["cells"])]
 assert all(g.is_valid for g in masks)
 for key,mask in zip(ids,masks):
  if key in f:
   t=f[key]['properties'];assert t['roi']==r['id'] and (t['dx_um'],t['dy_um'])==(r['dx'],r['dy']) and mask.equals(shape(f[key]['geometry']))
 X,Y,w=np.linalg.inv(H)@np.vstack((np.asarray(p.exterior.coords).T-np.array([[dx],[dy]]),np.ones(len(p.exterior.coords))))
 a,b=np.array([X/w,Y/w])*4+1.5
 y,x=np.mgrid[max(0,int(b.min())-1):min(3350,int(b.max())+2),max(0,int(a.min())-1):min(3350,int(a.max())+2)].reshape(2,-1)
 U,V,w=H@np.array([(x-1.5)/4,(y-1.5)/4,np.ones(len(x))]);U=U/w+dx;V=V/w+dy
 keep=sh.contains_xy(p,U,V)
 x,y,U,V=[z[keep] for z in (x,y,U,V)]
 d=sh.distance(np.array(masks)[:,None],sh.points(U,V)[None,:])*u
 for l,key in enumerate(ids):
  if key in f and key not in audit.index:d[l]=np.inf
 best=d.min(axis=0);unique=(d==best).sum(axis=0)==1
 for l,key in enumerate(ids):
  if key not in audit.index:continue
  assert not np.any((d[l]==best)&(best<=3)&~unique)
  for t in np.flatnonzero((d[l]==best)&unique&(best<=3)):
   rows.append([key,r['id'],'inside' if best[t]==0 else 'outer',best[t],x[t],y[t],U[t],V[t],3350*y[t]+x[t]])
df=pd.DataFrame(rows,columns='ID ROI zone distance_um array_col array_row image_x image_y j'.split())
assert df.j.is_unique and set(df.ID)==set(audit.index)
n=sp.csc_matrix((m['data'][:],m['indices'][:],ptr),shape=tuple(m['shape'][:]))[:,df.j.values]
df['all_genes']=np.asarray(n.sum(axis=0)).ravel()
df[markers]=n[col].T.toarray()
df['primary']=df[primary].sum(axis=1)
df['barcode']=m['barcodes'][np.sort(df.j.values)].astype(str)[np.argsort(np.argsort(df.j.values))]
assert all(q.barcode==f's_002um_{q.array_row:05}_{q.array_col:05}-1' for q in df.itertuples())
df.drop(columns='j').to_csv('positions.csv.gz',index=False)
def tally(t):return t.groupby('ID')[['all_genes','primary']+markers].sum().reindex(audit.index,fill_value=0)
A=tally(df[df.zone=='inside']);B=tally(df[df.zone=='outer']);T=A+B
assert (T.all_genes==audit.all_combined).all() and (A.primary==audit.primary_inside).all() and (T.primary==audit.primary_combined).all()
assert tuple([T.all_genes.sum(),A.primary.sum(),T.primary.sum()])==tuple(json.load(open(rev/'expected_totals.json')))
assert (A.all_genes==audit.all_inside).all()
Path("CD1-final.geojson").write_bytes((rev/"review.geojson").read_bytes())
sp.save_npz("sites_by_gene.npz",n.T.tocsr())
pd.DataFrame(dict(symbol=names,id=m["features/id"][:].astype(str))).to_csv("features.csv",index=False)
for name,z in zip(['inside','outer','combined'],[A,B,T]):z.to_csv(name+'.csv')
summary=[]
for gene,panel in [(g,[g]) for g in genes]+[('Seven core',genes[:7]),('Any of nine',genes)]:
 a,b,t=[z[panel].sum(axis=1) for z in [A,B,T]]
 same=df[(df.primary>0)&(df[panel].sum(axis=1)>0)]
 summary.append([gene,a.sum(),b.sum(),t.sum(),sum(a>0),sum(b>0),sum((a>0)&(b>0)),sum((a==0)&(b>0)),sum(t>0),sum((a>0)&(A.primary>0)),same.ID.nunique(),same[same.zone=='inside'].ID.nunique(),t[t>0].index.str[:7].nunique()])
s=pd.DataFrame(summary,columns='marker in_UMI outer_UMI total_UMI in_masks outer_masks both_masks outer_only any_masks both_panels_inside same_site_masks same_site_inside ROIs'.split())
print(s.to_string(index=False));s.to_csv('markers.csv',index=False)
print(df.groupby('zone')[['all_genes','primary']].sum(),df.zone.value_counts())
print('inside co-detection');print(A.loc[(A.primary>0)&(A[genes].sum(axis=1)>0),['primary']+genes].to_string())
print('co-sites');print(df.loc[(df.primary>0)&(df[genes].sum(axis=1)>0),['ID','zone','primary']+genes].to_string(index=False))
print(sys.version,sh.__version__,pd.__version__,np.__version__,h5py.__version__)
