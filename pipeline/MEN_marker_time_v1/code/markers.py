from pathlib import Path as P
import csv,hashlib,json,sys,shutil,numpy as np,scipy,scipy.sparse as sp,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
o=P(__file__).resolve().parents[1];d=P('shared/GSE303705_MEN_NEN_v1.5');m=d/'04_Master_Datasets';a=d/'05_Analysis/MEN';inputs={}
def inp(p):
 inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return p
def read(p):return list(csv.DictReader(inp(p).open()))
def save(k,l):
 with (o/k).open('x') as f:
  w=csv.DictWriter(f,l[0]);w.writeheader();w.writerows(l)
cells=read(m/'Cellular_masks.csv');F=read(m/'Features.csv');X=sp.load_npz(inp(m/'Nuclei_by_gene.npz'))
ss=read(a/'samples.csv');de={r['feature_id']:r for r in read(a/'all_tested.csv')};pub={r['feature_id']:r for r in read(a/'published.csv')};ab={r['feature_id']:r for r in read(a/'abundance.csv')}
panel='Dcn Gas6 Aebp1 Wnt5a Bcam C3 Fmo2'.split();co=['D0','D1+D2','D3','D5']
rows=[];summary=[]
for i,r in enumerate(F):
 g=r['gene'];f=r['feature_id']
 if g not in panel+['Igfbp7'] and f not in pub:continue
 z=dict(gene=g,feature_id=f,panel=g in panel,published_age=pub.get(f,{}).get('age',''))
 group=[]
 for s in ss:
  ix=[l for l,t in enumerate(cells) if t['mouse']==s['mouse'] and t['conditional_call']=='MEN']
  assert len(ix)==int(s['n']) and X[ix].sum()==int(s['umis']) and all(cells[l]['array']==s['array'] and cells[l]['day']==s['day'] and cells[l]['source_uid'].startswith(s['array']+':') for l in ix)
  v=X[ix,i].toarray().ravel();group.append(dict(**z,**s,UMI=int(v.sum()),CPM=v.sum()*1e6/int(s['umis']),positive=sum(v>0),pct=100*np.mean(v>0)))
 rows+=group
 for c in co:
  x=[t for t in group if t['group']==c];avg=np.mean([t['CPM'] for t in x]);assert np.isclose(avg,float(ab[f][c]))
  z[c+'_CPM']=round(avg,2);z[c+'_positive']=sum(t['positive'] for t in x);z[c+'_n']=sum(int(t['n']) for t in x);z[c+'_mean_pct']=round(np.mean([t['pct'] for t in x]),2)
 z.update({k:de.get(f,{}).get(k,'') for k in ['P','FDR','adjusted_FDR','logFC_D5_vs_D0','P_D5_vs_D0','FDR_D5_vs_D0']})
 summary.append(z)
 if g in panel+['Gpx3','Igfbp7']:print(g,[(int(z[c+'_positive']),z[c+'_n'],z[c+'_mean_pct']) for c in co])
save('summary.csv',summary);save('mice.csv',rows)
fig,axes=plt.subplots(3,3,figsize=(11,8.4));fig.subplots_adjust(top=.84,left=.075,right=.98,bottom=.11,hspace=.57,wspace=.28)
fig.text(.05,.94,'MEN marker expression across irradiation cohorts',size=19,weight='bold',color='#143552')
fig.text(.05,.895,'Each dot is one mouse. Bars show group means. The first seven genes define the MEN calls.',size=11)
for ax,g in zip(axes.flat,panel+['Gpx3','Igfbp7']):
 color='#006d70' if g in panel else '#7a4893'
 for j,c in enumerate(co):
  y=[t['CPM'] for t in rows if t['gene']==g and t['group']==c];ax.scatter(j+np.linspace(-.115,.115,len(y)),y,color=color,s=32);ax.plot([j-.25,j+.25],[np.mean(y)]*2,color='#1b3148',lw=2)
 ax.set_xticks(range(4),co);ax.set_title(g,loc='left',color=color,weight='bold');ax.spines[['right','top']].set_visible(False);ax.grid(axis='y',alpha=.2);ax.set_ylim(bottom=-ax.get_ylim()[1]*.05)
 if ax in axes[:,0]:ax.set_ylabel('CPM')
fig.text(.05,.029,'Different animals per cohort   •   3, 3, 2 and 2 mice   •   74, 52, 88 and 29 MEN masks   •   Scales vary by gene',fontsize=10)
for ext in ['png','pdf']:fig.savefig(o/('markers.'+ext),dpi=140)
(o/'config.json').write_text(json.dumps(dict(inputs=inputs,python=sys.version,modules=[np.__version__,scipy.__version__,matplotlib.__version__],samples=ss),indent=2))
