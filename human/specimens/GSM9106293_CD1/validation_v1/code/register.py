import cv2 as cv,numpy as np,pandas as pd,h5py,gzip,json,glob
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
cv.setNumThreads(3)
base='../../../shared/HE_review_v1/'
pre=base+'inputs/GSM9106293_CD1_'
p=pd.read_csv(pre+'tissue_positions.csv.gz')
sc=json.load(gzip.open(pre+'scalefactors_json.json.gz'))
s=sc['tissue_hires_scalef']; um=sc['microns_per_pixel']/s
a=p[['array_col','array_row']].values.astype(float)
b=p[['pxl_col_in_fullres','pxl_row_in_fullres']].values*s
H=cv.findHomography(a[::97],b[::97],0)[0]
def project(pt):return cv.perspectiveTransform(pt.reshape(-1,1,2),H).reshape(-1,2)
err=np.linalg.norm(project(a)-b,axis=1)*um
print('microns per pixel',um,'residual um median max',np.median(err),err.max(),H)
np.savetxt('grid_to_hires.txt',H)
im=cv.imread(base+'GSM9106293_CD1.png')[:,:,::-1].copy()
m=h5py.File(glob.glob('../../../shared/native_v1/GSM9106293-*/native_counts/outs/*.h5')[0])['matrix']
ptr=m['indptr'][:]; val=m['data'][:]
tot=np.zeros(len(ptr)-1,np.float32)
idx=np.flatnonzero(np.diff(ptr))
tot[idx]=np.add.reduceat(val,ptr[idx]);assert int(tot.sum(dtype='int64'))==int(val.sum(dtype='int64'))
tot=tot.reshape(3350,3350)
T=H@np.array([[.25,0,-.375],[0,.25,-.375],[0,0,1.]])
def warp(x):return cv.warpPerspective(x,T,(3350,3350),flags=cv.WARP_INVERSE_MAP|cv.INTER_LINEAR)
def bp(x):return cv.GaussianBlur(x,(0,0),1.5)-cv.GaussianBlur(x,(0,0),9)
rna=bp(np.log1p(tot))
rois=__import__('json').load(open('registration_fields.json'))
rows=[]
for name,channel in [('red',0),('green',1)]:
 stain=bp(warp(-np.log((im[:,:,channel].astype('f')+1)/256)))
 for i,(x,y) in enumerate([(0,0)]+rois):
  if i:
   u,v,w=np.linalg.inv(T)@[x,y,1];u,v=round(u/w),round(v/w)
   R=rna[max(0,v-95):v+95,max(0,u-95):u+95];S=stain[max(0,v-95):v+95,max(0,u-95):u+95]
  else:R,S=rna,stain
  c=cv.matchTemplate(S,R[15:-15,15:-15],cv.TM_CCOEFF_NORMED)
  dy,dx=np.unravel_index(c.argmax(),c.shape)
  rows.append([name,i,x,y,-2*(dx-15),2*(dy-15),c[15,15],c.max()])
df=pd.DataFrame(rows,columns='channel field x y dx_um dy_um corr0 peak'.split());print(df);df.to_csv('offsets.csv',index=False)
bins=pd.read_csv('bins.csv.gz');genes=pd.read_csv('genes.csv.gz')
import scipy.sparse as sp
n=sp.load_npz('native_8um.npz')
neuro=genes.symbol.isin('ELAVL2 ELAVL3 ELAVL4 PHOX2B PRPH SNAP25 STMN2'.split())
weight=np.asarray(n[neuro.values].sum(axis=0)).ravel()
x=bins.pxl_col_in_fullres.values*s;y=bins.pxl_row_in_fullres.values*s
fig,axs=plt.subplots(2,3,figsize=(12,8.6),layout='constrained')
for i,((cx,cy),ax) in enumerate(zip(rois,axs.flat),1):
 ax.imshow(im[cy-135:cy+135,cx-135:cx+135],extent=(-135,135,135,-135))
 mask=(abs(x-cx)<135)&(abs(y-cy)<135)&(weight>0)
 for col,lw,sz in [('k',2.5,22),('#00ffff',1.3,22)]:
  ax.scatter(x[mask]-cx,y[mask]-cy,s=sz,edgecolors=col,facecolors='none',linewidths=lw)
 ax.plot([-120,-120+50/um],[119]*2,color='k',lw=5);ax.plot([-120,-120+50/um],[119]*2,color='white',lw=3)
 ax.set_title('CD1–%d    ·    %d marker UMIs'%(i,weight[mask].sum()));ax.axis('off')
fig.suptitle('Published registration   |   circles mark neuronal panel–positive 8 µm bins   |   bars 50 µm')
fig.savefig('landmarks.jpg',dpi=140)
fig,axs=plt.subplots(1,3,figsize=(14,5.6),layout='constrained')
for ax,z,t in zip(axs,[bins.published,bins.delta,bins.changed],['Published UMIs','Native minus published UMIs','Differing genes']):
 ax.imshow(im[::6,::6],extent=(0,im.shape[1],im.shape[0],0))
 k=z!=0
 if k.any():
  lim=max(1,np.percentile(abs(z[k]),99))
  h=ax.scatter(x[k],y[k],c=z[k],s=.45,cmap='coolwarm' if t.startswith("Native") else 'viridis',vmin=-lim if t.startswith('Native') else 0,vmax=lim)
  fig.colorbar(h,ax=ax,shrink=.55,extend='both')
 ax.axis('off');ax.set_title(t+' / 8 µm bin')
fig.savefig('maps.jpg',dpi=145)
