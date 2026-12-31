import numpy as np,scipy.sparse as sp,sys,csv,json,itertools as it,shutil,hashlib
from scipy.optimize import linear_sum_assignment
from scipy.stats import false_discovery_control
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path as P
def read(f):return list(csv.DictReader(open(f)))
cfg=json.load(open('config.json'));genes=open('genes.txt').read().split();panel=cfg['panel'];mice=cfg['paired']
a={(r['scope'],r['gene'],r['group']):r for r in read('expression.csv')}
t={r['gene']:r for r in read('tested.csv')}
m=P('../GSE303705_MEN_NEN_v1.5/04_Master_Datasets');C=read(m/'Cellular_masks.csv');F=[r['gene'] for r in read(m/'Features.csv')];X=sp.load_npz(m/'Nuclei_by_gene.npz')[:,[F.index(g) for g in genes]].toarray()
L=np.array([int(r['UMIs']) for r in C]);pairs=[];D=[]
for k in mice:
 b,c=[[i for i,r in enumerate(C) if r['mouse']==k and r['conditional_call']==x and L[i]] for x in ['MEN','NEN']]
 i,j=linear_sum_assignment(abs(np.log(L[b,None])-np.log(L[c])))
 p,q=np.array(b)[i],np.array(c)[j]
 pairs.extend([[k,C[u]['source_uid'],C[v]['source_uid'],L[u],L[v]] for u,v in zip(p,q)])
 D.append((X[p]>0).mean(0)-(X[q]>0).mean(0))
with open('pairs.csv','x') as h:
 w=csv.writer(h);w.writerow(['mouse','MEN','NEN','MEN_depth','NEN_depth']);w.writerows(pairs)
print('pairs',len(pairs),np.median([abs(r[3]/r[4]-1) for r in pairs]))
B=np.array([[[float(a[k,g,x]['CPM']) for g in genes] for k in mice] for x in ['MEN','NEN']])
sign=np.array(list(it.product([-1,1],repeat=len(mice))))
out=[]
for g in genes:
 r=dict(gene=g,feature_id=a['All',g,'MEN']['feature_id'],classification_gene=g in panel)
 for i,x in enumerate(['MEN','NEN']):
  z=a['All',g,x];r.update({x+'_'+k:z[k] for k in ['positive','n','pct','UMIs','library','CPM']});r[x+'_mean_CPM_paired_mice']=B[i,:,genes.index(g)].mean()
 r.update({k:t.get(g,{}).get(k,'') for k in ['logFC','PValue','panel_FDR']});out.append(r)
for label,v in [('CPM',B[0]-B[1]),('matched_pct',np.array(D)*100)]:
 p=(abs(sign@v)>=abs(v.sum(0))-1e-8).mean(0);ix=[i for i,g in enumerate(genes) if g not in panel]
 for j,q in zip(ix,false_discovery_control(p[ix])):
  out[j].update({label+'_mean_difference':v[:,j].mean(),label+'_P':p[j],label+'_BH':q})
 print(label,[(genes[i],round(v[:,i].mean(),2),p[i],out[i][label+'_BH']) for i in sorted(ix,key=lambda i:p[i])[:5]])
with open('summary.csv','x') as h:
 w=csv.DictWriter(h,out[0]);w.writeheader();w.writerows(out)
fig,axs=plt.subplots(1,2,figsize=(10,14),gridspec_kw={'width_ratios':[1,1.1]});fig.subplots_adjust(top=.89,bottom=.08,left=.15,right=.96,wspace=.14)
fig.text(.055,.96,'MEN and NEN marker expression',weight='bold',size=20,color='#12324a')
fig.text(.055,.93,'D0 through D5     /     245 MEN masks and 387 NEN masks     /     10 mice in the paired analysis',size=11)
for j,ax in enumerate(axs):
 for i,(x,col) in enumerate(zip(['MEN','NEN'],['#00786a','#a34b82'])):
  vals=[float(r[x+('_pct' if j==0 else '_mean_CPM_paired_mice')]) for r in out]
  ax.barh(np.arange(50)+i*.34-.17,vals,.32,color=col,label=x)
 ax.set_ylim(49.6,-.6);ax.set_yticks(range(50),[g+(' *' if g in panel else '') for g in genes] if not j else ['']*50);ax.set_axisbelow(True);ax.grid(axis='x',alpha=.18);ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0)
 ax.set_title(['Positive masks (%)','Mean CPM within paired mice'][j],loc='left',pad=14,weight='bold')
axs[0].legend(loc='lower right');fig.text(.055,.024,'* Used for classification. Positive means ≥1 assigned UMI. Left includes all classified masks. Right weights each mouse equally.',size=10)
for ext in ['png','pdf']:fig.savefig('comparison.'+ext,dpi=145)
