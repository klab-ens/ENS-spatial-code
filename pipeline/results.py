from pathlib import Path as P
import csv,sys,json,collections
import scipy.sparse as sp,numpy as np,pyarrow.parquet as pq
v=P(sys.argv[1]);master=v/'04_Master_Datasets'
def tab(f):return list(csv.DictReader(f.open()))
def write(f,rows):
 with f.open('w') as dest:
  w=csv.DictWriter(dest,rows[0]);w.writeheader();w.writerows(rows)
F=tab(master/'Features.csv');names=[x['gene'] for x in F]
positions=collections.defaultdict(list)
targets={r['feature_id']:j for j,r in enumerate(F) if r['gene'] in ['Apod','Itln1','Grem1','Stat1','Defa24','Lyz1','Scgn']}
owners={r['position']:r['owner'] for r in tab(master/'All_positions.csv')}
for b in pq.ParquetFile(P(sys.argv[2])/'04_Master_Datasets/Master_Spatial_Transcripts.parquet').iter_batches(columns=['position','feature_id','raw_UMIs']):
 for p,f,num in zip(*b.to_pydict().values()):
  if f in targets and owners[p]:positions[owners[p],targets[f]].append((p,num))
d=v/'05_Analysis';old=P('shared/MEN_NEN_workflow_v1/replay')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
co=['D0','D1+D2','D3','D5']
classes=['MEN','NEN']
db={};hits=[];hist=[];sig=[];examples=[]
cells=tab(master/'Cellular_masks.csv');X=sp.load_npz(master/'Nuclei_by_gene.npz')
fig,axs=plt.subplots(2,4,figsize=(13,6.3));fig.subplots_adjust(top=.82,bottom=.14,left=.065,right=.98,wspace=.34,hspace=.55)
fig.text(.04,.94,'Expression across post-irradiation cohorts',fontsize=19,weight='bold',color='#17364b')
fig.text(.04,.887,'Each dot represents one mouse. Horizontal bars show group means. Vertical scales vary by gene.',fontsize=11)
for ii,k in enumerate(classes):
 path=d/k;ss=tab(path/'samples.csv');a=tab(path/'counts.csv');geneset=tab(path/'all_tested.csv')
 prev={r['feature_id']:r for r in tab(old/k/'all_tested.csv')}
 vals=np.array([[int(r[t['mouse']])*1e6/int(t['umis']) for t in ss] for r in a])
 assert [r['feature_id'] for r in a]==[x['feature_id'] for x in F]
 with (path/'mouse_CPM.csv').open('w') as h:
  w=csv.writer(h);w.writerow(['feature_id','gene']+[t['mouse'] for t in ss]);w.writerows([[r['feature_id'],r['gene'],*x] for r,x in zip(a,vals)])
 for r in geneset:
  h=prev.get(r['feature_id'],{})
  if min(float(x) for t,x in r.items() if 'FDR' in t)<.05:hits.append(dict(cell=k,**r,previous_global_FDR=h.get('FDR',''),previous_adjusted_global_FDR=h.get('adjusted_FDR','')))
  for key in r:
   if 'FDR' in key and float(r[key])<.05:
    sig.append(dict(cell=k,model='array adjusted' if key.startswith('adjusted') else 'primary',gene=r['gene'],feature_id=r['feature_id'],comparison=key.split('FDR')[-1].lstrip('_') or 'global',log2FC=r.get(key.replace('FDR','logFC'),''),FDR=r[key],prior_FDR=h.get(key,'')))
  r['prior']=h.get('FDR','');r['priorAdjusted']=h.get('adjusted_FDR','')
 db[k]=geneset
 for j,g in enumerate([['Apod','Itln1','Grem1','Stat1'],['Defa24','Lyz1','Scgn','Apod']][ii]):
  t=names.index(g);ax=axs[ii,j];col=['#007d73','#88499b'][ii]
  for i,c in enumerate(co):
   y=vals[t,[r['group']==c for r in ss]];ax.scatter(i+np.linspace(-.14,.14,len(y)),y,color=col,s=28)
   ax.plot([i-.24,i+.24],[y.mean()]*2,color='#182c43',lw=2)
   ids=[h for h,r in enumerate(cells) if r['mouse'] in [x['mouse'] for x in ss if x['group']==c] and r['conditional_call']==k and int(r['neuronal_UMIs'])>0 and X[h,t]>0]
   if ids:
    h=max(ids,key=lambda h:(X[h,t],int(cells[h]['neuronal_UMIs'])));r=cells[h]
    pts=positions[r["source_uid"],t];assert sum(num for p,num in pts)==X[h,t]
    examples.append(dict(cell=k,group=c,gene=g,mouse=r['mouse'],region=r['region'],mask=r['mask'],UMIs=X[h,t],neuronal_UMIs=r['neuronal_UMIs'],source_uid=r['source_uid'],native_positions='|'.join(z[0] for z in pts)))
  ax.set_title(k+'   /   '+g,loc='left',color=col,weight='bold');ax.set_xticks(range(4),co);ax.set_ylim(bottom=-.045*ax.get_ylim()[1]);ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
  if j==0:ax.set_ylabel('CPM')
fig.text(.04,.035,'Raw counts per million assigned UMIs within class. Different mice at each timepoint. Selected genes are descriptive examples.',fontsize=10)
fig.savefig(d/'expression.png',dpi=160);fig.savefig(d/'expression.pdf')
write(d/'examples.csv',examples);write(d/'hits.csv',hits);write(d/'significant_tests.csv',sig)
key=lambda r:(r['cell'],r['array_adjusted'],r['comparison'],r['set'])
prior={key(r):r for r in tab(old/'tests.csv')}
for r in tab(d/'tests.csv'):
 h=prior.get(key(r),{});hist.append(dict(**r,previous_q=h.get('q',''),previous_genes=h.get('NGenes','')))
write(d/'pathway_history.csv',hist)
db['paths']=hist
(d/'results.html').write_text((P(__file__).parent/"template.html").read_text().replace('PAYLOAD',json.dumps(db,separators=(',',':'))))
