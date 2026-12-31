from pathlib import Path as P
import numpy as np,json,csv,itertools as it,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
o=P(__file__).resolve().parents[1]
def read(name):return list(csv.DictReader((o/(name+'.csv')).open()))
A=[x for x in read('masks') if x['eligible']=='True'];M=read('per_mouse');pairs=read('depth_pairs')
for x in A:x['IFN_minus_Ifitm2']=int(x['IFN6'])-int(x['Ifitm2'])
res=[];mouse=[]
for mode in ['main','depth_matched','Gas6_positive_only']:
 L=A
 if mode=='depth_matched':L=[x for x in A if x['source_uid'] in {p[k] for p in pairs for k in ('target','other')}]
 if mode=='Gas6_positive_only':L=[x for x in A if int(x['Gas6'])]
 for g in ['IFN6','IFN_minus_Ifitm2','IFN_all','C3']+json.load(open(o/'config.json'))['primary']:
  dif=[]
  for s in M:
   t,b=[[x for x in L if x['mouse']==s['mouse'] and x['target']==k] for k in ['True','False']]
   if not t or not b:continue
   def cpm(l):return 1e6*sum(int(x[g]) for x in l)/sum(int(x['UMIs']) for x in l)
   dif.append(cpm(t)-cpm(b))
   mouse.append([mode,g,s['mouse'],s['cohort'],cpm(t),cpm(b)])
  p=np.mean(abs(np.array(list(it.product([-1,1],repeat=len(dif))))@dif)>=abs(sum(dif))-1e-8)
  t,b=[[x for x in L if x['target']==k] for k in ['True','False']]
  res.append([mode,g,len(t),sum(int(x[g])>0 for x in t),len(b),sum(int(x[g])>0 for x in b),cpm(t),cpm(b),np.mean(dif),sum(x>0 for x in dif),p])
for name,head,l in [('abundance','mode gene target_n target_positive other_n other_positive pooled_target_CPM pooled_other_CPM mean_mouse_CPM_difference higher_mice two_sided_P',res),('mouse_CPM','mode gene mouse cohort target_CPM other_CPM',mouse)]:
 with (o/(name+'.csv')).open('x') as h:w=csv.writer(h);w.writerow(head.split());w.writerows(l)
fig,ax=plt.subplots(1,2,figsize=(10.5,4.8),gridspec_kw={'width_ratios':[1,1.25]});fig.subplots_adjust(top=.77,bottom=.22,left=.075,right=.98,wspace=.27)
fig.text(.04,.91,'Dcn− / Gas6+ MENs after irradiation',fontsize=18,weight='bold',color='#15354d')
fig.text(.04,.845,'Each dot is a different mouse. Short bars show cohort means. The right panel pools masks for description.',fontsize=10)
for i,c in enumerate(['D0','D1+D2','D3','D5']):
 l=[r for r in M if r['cohort']==c];y=[float(r['pct']) for r in l];x=i+np.linspace(-.17,.17,len(l))
 ax[0].scatter(x,y,c='#00786a',s=36)
 ax[0].plot([i-.27,i+.27],[np.mean(y)]*2,c='#132a45',lw=2)
 for j,r in enumerate(l):ax[0].text(x[j],y[j]+2,r['mouse'],fontsize=8,ha='center')
ax[0].set(ylim=(0,62),xticks=range(4),xticklabels=['D0','D1+D2','D3','D5'],ylabel='Dcn− / Gas6+ among MENs (%)')
ax[0].set_title('Subgroup frequency',loc='left',weight='bold')
ax[1].set_title('Detection across all cohorts',loc='left',weight='bold')
for j,k in enumerate(['True','False']):
 l=[r for r in A if r['target']==k];v=[100*sum(int(r[g])>0 for r in l)/len(l) for g in ['C3','IFN6','IFN_minus_Ifitm2']]
 bars=ax[1].bar(np.arange(3)+.33*(j-.5),v,.32,color=['#00786a','#849bb6'][j],label=['Dcn− / Gas6+ (36)','Other MENs (207)'][j])
 ax[1].bar_label(bars,fmt='%.1f%%',fontsize=9,padding=3)
ax[1].set(ylim=(0,128),yticks=range(0,101,25),xticks=range(3),xticklabels=['C3','Any IFN gene','IFN excluding\nIfitm2'],ylabel='Positive masks (%)');ax[1].legend(loc='upper left',ncol=2,frameon=False,fontsize=9)
for a in ax:a.spines[['top','right']].set_visible(False);a.grid(axis='y',alpha=.16);a.set_axisbelow(True)
fig.text(.04,.035,'At least two MEN masks per mouse. IFN panel includes Stat1, B2m, Gbp2, Isg15, Ifitm2 and Irgm1. Detection requires ≥1 UMI.',fontsize=9)
for ext in ['png','pdf']:fig.savefig(o/('overview.'+ext),dpi=150)
