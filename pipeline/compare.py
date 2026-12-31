from pathlib import Path as P
import csv,sys,math,hashlib,json
o=P(sys.argv[2]);prior=P(sys.argv[1]);cur=o/'current'
def read(p):return list(csv.DictReader(p.open()))
def save(name,a):
 with (o/(name+'.csv')).open('w') as f:
  w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
def index(p):return {r['feature_id']:r for r in read(p)}
A,B=[index(d/'NEN/all_tested.csv') for d in (prior,cur)]
assert (prior/'MEN/all_tested.csv').read_bytes()==(cur/'MEN/all_tested.csv').read_bytes()
sub={k:index(cur/("NEN/"+k+".csv")) for k in ("without_Rep1","same_as_MEN")}
a=[];changes=[]
for k in A[next(iter(A))]:
 if 'FDR' not in k:continue
 for i in sorted(A.keys()|B.keys()):
  x=A.get(i,{});y=B.get(i,{})
  old=x.get(k,'filtered');new=y.get(k,'filtered')
  sig=lambda z:z!='filtered' and float(z)<.05
  if sig(old) or sig(new):
   v=dict(gene=(x or y)['gene'],test=k,previous_FDR=old,current_FDR=new,change='retained' if sig(old) and sig(new) else ('gained' if sig(new) else 'lost'))
   changes.append(v)
save('NEN_significance',changes)
for i in sorted(A.keys()|B.keys()):
 x=A.get(i,{});y=B.get(i,{})
 r=dict(gene=(x or y)['gene'],feature_id=i,previous_FDR=x.get('FDR','filtered'),current_FDR=y.get('FDR','filtered'))
 for k in ('D1+D2','D3','D5'):
  r[k+'_vs_D0_logFC']=y.get('logFC_'+k+'_vs_D0','');r[k+'_vs_D0_FDR']=y.get('FDR_'+k+'_vs_D0','')
 for k in ('without_Rep1','same_as_MEN'):
  r[k+'_FDR']=sub[k].get(i,{}).get('FDR','filtered')
 r['prior_array_FDR']=x.get('adjusted_FDR','filtered');r['array_FDR']=y.get('adjusted_FDR','filtered')
 a.append(r)
save('NEN_comparison',sorted(a,key=lambda r:float(r['current_FDR']) if r['current_FDR']!='filtered' else 2))
paired=[]
for mode in ('pooled','time','array'):
 a,b=[index(o/(v+'_paired')/(mode+'.csv')) for v in ('previous','current')]
 if mode=='pooled':
  for r in read(prior.parents[1]/'MEN_NEN_50genes_v1/tested.csv'):
   assert all(math.isclose(float(r[l]),float(a[r['id']][k]),rel_tol=1e-8) for l,k in [('logFC','logFC_overall'),('genome_FDR','FDR_overall')])
 for k in next(iter(a.values())):
  if 'FDR' not in k:continue
  z=dict(model=mode,contrast=k)
  for v,j in [('prior',a),('current',b)]:
   top=min(j.values(),key=lambda r:float(r[k]))
   z.update({v+'_min_FDR':top[k],v+'_top':top['gene'],v+'_significant':' '.join(r['gene'] for r in j.values() if float(r[k])<.05) or 'none'})
  paired.append(z)
save('paired_comparison',paired)
paths=[]
for kind,p,q in [('time_course',prior,cur),('paired',o/'previous_paired',o/'current_paired')]:
 def key(r):return (r.get('cell','paired'),r.get('model',r.get('array_adjusted')),r['comparison'],r['set'])
 old={key(r):r for r in read(p/'tests.csv')};new={key(r):r for r in read(q/'tests.csv')}
 for x in sorted(old.keys()|new.keys()):
  row=dict(zip(['class','model','contrast','set'],x))
  for tag,d in [('prior',old),('current',new)]:
   for n in ['NGenes','Direction','PValue','q']:row[tag+'_'+n]=d.get(x,{}).get(n,'filtered')
  paths.append(row)
save('pathway_comparison',paths)
import matplotlib.pyplot as plt,numpy as np
fig,ax=plt.subplots(figsize=(8,3.8));genes=['Defa24','Lyz1','Scgn','Serpina3n']
v=[next(r for r in B.values() if r['gene']==g) for g in genes]
ks=['D1+D2_vs_D0','D3_vs_D0','D5_vs_D0']
z=np.array([[float(r['logFC_'+k]) for k in ks] for r in v]);ax.imshow(z,cmap='RdBu_r',vmin=-3.6,vmax=3.6,aspect='auto')
ax.set(xticks=range(3),xticklabels=['D1+D2','D3','D5'],yticks=range(4),yticklabels=genes)
ax.xaxis.tick_top();ax.tick_params(length=0,pad=7)
for (i,j),x in np.ndenumerate(z):ax.text(j,i,f'{x:+.2f}'+(' *' if float(v[i]['FDR_'+ks[j]])<.05 else ''),ha='center',va='center',color='white' if abs(x)>1.85 else '#102339',weight='bold')
for p in ax.spines.values():p.set_visible(False)
fig.subplots_adjust(top=.76,bottom=.17,left=.18,right=.97)
fig.text(.03,.91,'NEN expression relative to D0',fontsize=16,weight='bold')
fig.text(.03,.045,'Log₂ fold change for the four global hits  •  * Contrast FDR < 0.05  •  Primary mouse-level model',fontsize=9)
fig.savefig(o/'NEN.png',dpi=170)
