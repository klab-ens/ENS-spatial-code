from pathlib import Path
import numpy as np,pandas as pd,shapely as sh,h5py,json,scipy.sparse as sp
f=pd.read_csv('genes.csv',keep_default_na=False);m=pd.read_csv('masks.csv')
x=sp.load_npz('combined.npz').toarray()
rows=[]
import sys
if '--cached' in sys.argv:
 cached=pd.read_csv('context.csv',keep_default_na=False)
 assert np.array_equal(cached.id,f.id)
 for s in ['CD1','CD2']:assert np.array_equal(cached[s+'_assigned'],x[m.cd==s].sum(0))
for cd,base,run in [('CD1',Path('../..'),'9106293'),('CD2',Path('../../../GSM9106294_CD2'),'9106294')]:
 if '--cached' in sys.argv:break
 D=json.load(open(base/'cellular_v1/cells.json'));H=np.loadtxt(base/'validation_v1/grid_to_hires.txt')
 z=m.cd==cd
 p=pd.read_csv(base/(cd+'_final_v1/positions.csv.gz'));assigned=set(p.array_row*3350+p.array_col)
 js=set()
 for r in D['roi']:
  if r['id'] not in set(m.roi[z]):continue
  poly=sh.Polygon(r['poly']);dx=r['dx']/D['um'];dy=r['dy']/D['um']
  X,Y,w=np.linalg.inv(H)@np.vstack((np.asarray(poly.exterior.coords).T-np.array([[dx],[dy]]),np.ones(len(poly.exterior.coords))))
  a,b=np.array([X/w,Y/w])*4+1.5
  y,c=np.mgrid[max(0,int(b.min())-1):min(3350,int(b.max())+2),max(0,int(a.min())-1):min(3350,int(a.max())+2)].reshape(2,-1)
  U,V,w=H@np.array([(c-1.5)/4,(y-1.5)/4,np.ones(len(c))])
  js.update((3350*y+c)[sh.contains_xy(poly,U/w+dx,V/w+dy)])
 assert assigned<=js
 h=h5py.File(next(Path('../../../../shared/native_v1').glob('GSM'+run+'-*/native_counts/outs/*.h5')))['matrix']
 mat=sp.csc_matrix((h['data'][:],h['indices'][:],h['indptr'][:]),shape=tuple(h['shape'][:]))
 for name,a in [('assigned',x[z].sum(0)),('other',mat[:,sorted(js-assigned)].sum(1).A1)]:
  f[cd+'_'+name]=a;f[cd+'_'+name+'_CPM']=1e6*a/a.sum()
  print(cd,name,a.sum())
 del mat
if '--cached' in sys.argv:f=cached
else:f.to_csv('context.csv',index=False)
print(f[f.symbol.isin(['IGKC','IGHG1','VIP','GAL','SCG2','PENK','FOS','IFI6'])].round().to_string(index=False))
for group in ['Positive','Negative']:
 g=pd.read_csv(group+'.csv.gz',keep_default_na=False);den=~f.symbol.isin(['IGKC','IGHG1'])
 def norm(cd):
  y=x[(m.cd==cd)&(m.group==group)].sum(0)
  return pd.Series(1e6*y/y[den].sum(),index=f.id)
 g['delta_excl_IGKC_IGHG1']=g.id.map(norm('CD1')-norm('CD2'))
 g.loc[g.symbol.isin(['IGKC','IGHG1']),'delta_excl_IGKC_IGHG1']=np.nan
 g['same_direction_pct']=pd.to_numeric(g.same_direction_pct,errors='coerce')
 g['abs_matched_delta']=abs(g.matched_delta)
 g['all_checks']=(g.consistent&(g.delta_CPM*g.nine_delta>0)&(g.delta_CPM*g.delta_excl_IGKC_IGHG1>0))
 g.to_csv(group+'_all.csv',index=False)
 a=g[g.published&~g.defining&(g.CD1_UMIs+g.CD2_UMIs>0)].sort_values('abs_matched_delta',ascending=False)
 a.to_csv(group+'_ranked.csv',index=False)
 print(group,a[a.symbol.isin('VIP GAL SCG2 PENK FOS IFI6 NR4A1 EGR1 CARTPT SNAP25'.split())][['symbol','delta_CPM','matched_delta','same_direction_pct','all_checks']].round(2).to_string(index=False))
