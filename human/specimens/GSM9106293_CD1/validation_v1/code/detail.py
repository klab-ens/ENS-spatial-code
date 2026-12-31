import numpy as np,h5py,glob,pandas as pd,json,scipy.sparse as sp
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')
d=sp.load_npz('differences.npz');print('single',np.sum(abs(d.data)==1))
g=pd.read_csv('genes.csv.gz')
for genes in ['ELAVL2 ELAVL3 ELAVL4 PHOX2B PRPH SNAP25 STMN2','DCN AEBP1 GAS6 WNT5A C3 BCAM FMO2']:
 print(genes,g[g.symbol.isin(genes.split())][['native','published','changed']].sum())
m=h5py.File(glob.glob('../../../shared/native_v1/GSM9106293-*/native_counts/outs/*.h5')[0])['matrix']
ptr=m['indptr'][:]
ii=np.where(np.isin(m['features/name'][:].astype(str),'ELAVL2 ELAVL3 ELAVL4 PHOX2B PRPH SNAP25 STMN2'.split()))[0]
k=np.flatnonzero(np.isin(m['indices'][:],ii));j=np.searchsorted(ptr,k,side='right')-1
a=np.loadtxt('grid_to_hires.txt')@np.array([(j%3350-1.5)/4,(j//3350-1.5)/4,np.ones(len(j))])
x,y=a[:2]/a[2]
im=np.array(Image.open('../../../shared/HE_review_v1/GSM9106293_CD1.png'))
um=1.3982161097779933
for part in range(2):
 fig,axs=plt.subplots(3,3,figsize=(10,10.8),layout='constrained')
 for row,t in enumerate(pd.read_csv('offsets.csv').iloc[1+part*3:4+part*3].itertuples()):
  X,Y=t.x,t.y
  for col,title in enumerate([f'CD1–{t.field}    H&E','Published transform',f'Test shift ({t.dx_um:+}, {t.dy_um:+}) µm']):
   ax=axs[row,col];ax.imshow(im[Y-110:Y+110,X-110:X+110],extent=(-110,110,110,-110))
   if col:
    u=x-X+(col==2)*t.dx_um/um;v=y-Y+(col==2)*t.dy_um/um
    mask=(abs(u)<110)&(abs(v)<110)
    ax.scatter(u[mask],v[mask],s=10,color='#00ffff',edgecolor='black',linewidth=.45)
   for co,w in [('k',5),('white',3)]:ax.plot([-97,-97+50/um],[98,98],color=co,lw=w)
   ax.axis('off');ax.set_title(title)
 fig.suptitle('CD1    |    Neuronal panel–positive 2 µm positions    |    50 µm scale bars')
 fig.savefig(f'review{part+1}.jpg',dpi=165)
for f in ['review1','review2','maps']:
 im=Image.open(f+'.jpg');im.thumbnail((800,800));im.save(f+'-small.jpg',quality=90)
