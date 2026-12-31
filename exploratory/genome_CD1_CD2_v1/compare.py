import numpy as np,pandas as pd,scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
m=pd.read_csv('masks.csv');f=pd.read_csv('genes.csv',keep_default_na=False)
x=sp.load_npz('combined.npz').toarray();ins=sp.load_npz('inside.npz').toarray()
rng=np.random.default_rng(302569);N=2000
def rate(a):return a*1e6/a.sum()
for group in ['Positive','Negative']:
 idx=[np.where((m.cd==s)&(m.group==group))[0] for s in ['CD1','CD2']]
 a,b=idx;g=f.copy()
 def delta(x,i,j):return rate(x[i].sum(0))-rate(x[j].sum(0))
 for label,j in zip(['CD1','CD2'],idx):
  y=x[j];g[label+'_UMIs']=y.sum(0);g[label+'_CPM']=rate(y.sum(0));g[label+'_masks']=(y>0).sum(0)
  g[label+'_ROIs']=sum(x[j[m.roi.values[j]==r]].sum(0)>0 for r in set(m.roi.values[j]))
  g[label+'_inside']=ins[j].sum(0)
 diff=delta(x,a,b);g['delta_CPM']=diff;g['inside_delta']=delta(ins,a,b);g['outer_delta']=delta(x-ins,a,b)
 for panel,genes in [('nine',['GPX3','IGFBP7'])]:
  pos=(m.group=='Positive')|(x[:,f.symbol.isin(genes)].sum(1)>0)
  ii,jj=[np.where((m.cd==s)&(pos==(group=='Positive')))[0] for s in ['CD1','CD2']]
  g['nine_delta']=delta(x,ii,jj)
 omit=np.stack([delta(x,a[m.roi.values[a]!=r],b[m.roi.values[b]!=r]) for r in sorted(set(m.roi.values[np.r_[a,b]]))])
 g['leave_ROI_min']=omit.min(0);g['leave_ROI_max']=omit.max(0)
 depth=x.sum(1);i,j=linear_sum_assignment(abs(np.log(depth[a,None]/depth[b])))
 A,B=a[i],b[j];t=np.minimum(depth[A],depth[B])
 pd.DataFrame(dict(CD1=m.ID.values[A],CD2=m.ID.values[B],depth1=depth[A],depth2=depth[B],matched=t)).to_csv(group+'_pairs.csv',index=False)
 print(group,len(t),t.sum(),depth[A].sum(),depth[B].sum())
 expected=x[A]*(t/depth[A])[:,None]-x[B]*(t/depth[B])[:,None]
 g['matched_delta']=expected.sum(0)*1e6/t.sum()
 active=np.where(x[np.r_[A,B]].sum(0)>0)[0]
 u=np.zeros((N,len(active)),dtype=np.int32)
 weights=rng.multinomial(len(t),np.full(len(t),1/len(t)),N)
 for l,(i,j,d) in enumerate(zip(A,B,t)):
  for k,sgn in [(i,1),(j,-1)]:
   w=x[k,active];p=np.where(w>0)[0];counts=w[p]
   r=counts if d==counts.sum() else rng.multivariate_hypergeometric(counts,d,size=N,method='marginals')
   u[:,p]+=sgn*weights[:,l,None].astype('i')*r.astype('i')
 assert (u.sum(1)==0).all()
 frac=np.zeros(len(f));frac[active]=(u*np.sign(diff[active])>0).mean(0)
 g['same_direction_pct']=np.where(diff!=0,frac*100,np.nan)
 g['consistent']=(diff*g.matched_delta>0)&(diff*g.inside_delta>0)&(diff*g.leave_ROI_min>0)&(diff*g.leave_ROI_max>0)
 g['abs_delta']=abs(diff);g=g.sort_values('abs_delta',ascending=False)
 g.to_csv(group+'.csv.gz',index=False,float_format='%.6f')
 g=g[(g.CD1_UMIs+g.CD2_UMIs>0)&g.published&~g.defining]
 print(len(g))
 for sign in [1,-1]:
  print(g[g.delta_CPM*sign>0].head(12)[['symbol','CD1_UMIs','CD2_UMIs','CD1_ROIs','CD2_ROIs','delta_CPM','matched_delta','same_direction_pct','consistent','nine_delta']].round(1).to_string(index=False))
