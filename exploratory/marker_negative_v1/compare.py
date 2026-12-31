import pandas as pd
core='DCN AEBP1 GAS6 C3 WNT5A FMO2 BCAM'.split()
rows=[];cells=[]
for cd in ['CD1','CD2']:
 d={z:pd.read_csv('../'+cd+'_'+z+'_table.csv',index_col='ID') for z in ['combined','inside','outer']}
 t=d['combined'];assert (t==d['inside']+d['outer']).all().all()
 for rule,genes in [('core',core),('nine',core+['GPX3','IGFBP7']),('published',list(t.loc[:,'GPX3':'ILDR2']))]:
  use=(t[genes].sum(axis=1)==0)&(t.primary>0)
  print(cd,rule,use.sum())
  for z,a in d.items():
   s=a[use];cells.append(s.assign(specimen=cd,zone=z,rule=rule))
   if not len(s):continue
   x=s.all_genes;y=s.primary
   rows.append(dict(specimen=cd,rule=rule,zone=z,n=len(s),all_UMIs=x.sum(),mean=x.mean(),median=x.median(),primary=y.sum(),primary_mean=y.mean(),primary_median=y.median(),primary_per10k=1e4*y.sum()/x.sum(),primary_positive=(y>0).sum(),**s.iloc[:,-7:].sum().to_dict()))
r=pd.DataFrame(rows);print(r.round(2).to_string(index=False));r.to_csv('summary.csv',index=False);pd.concat(cells).to_csv('profiles.csv')
