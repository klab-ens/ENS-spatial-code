import h5py,glob,numpy as np,json,cv2 as cv,base64
import pandas as pd
from shapely.geometry import Polygon
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from trace import xy,d
L=json.load(open('review.json'))
P=list(map(Polygon,L))
assert all(p.is_valid and all(p.disjoint(q) for q in P[:i]) for i,p in enumerate(P))
im=cv.imread('../../../shared/HE_review_v1/GSM9106293_CD1.png')
H=np.loadtxt('../validation_v1/grid_to_hires.txt')
def project(a):return cv.perspectiveTransform(np.array(a,dtype=float).reshape(-1,1,2),H).reshape(-1,2)
edge=project([[-.5,-.5],[837,-.5],[837,837],[-.5,837]])
cap=Polygon(edge)
m=h5py.File(glob.glob('../../../shared/native_v1/GSM9106293-*/native_counts/outs/*.h5')[0])['matrix']
names=m['features/name'][:].astype(str)
genes='ELAVL2 ELAVL3 ELAVL4 PHOX2B PRPH SNAP25 STMN2 UCHL1 TUBB2B RBFOX3 SYT1 SYP RET'.split()
idx=m['indices'][:];k=np.flatnonzero(np.isin(idx,np.flatnonzero(np.isin(names,genes))))
j=np.searchsorted(m['indptr'][:],k,side='right')-1
pos=project(np.c_[j%3350-1.5,j//3350-1.5]/4)
dots=[[round(x,2),round(y,2),genes.index(g),int(n)] for (x,y),g,n in zip(pos,names[idx[k]],m['data'][:][k])]
prior=pd.read_csv('../validation_v1/offsets.csv').iloc[1:7]
centers=np.array([[p.centroid.x,p.centroid.y] for p in P])
a,b=linear_sum_assignment(cdist(prior[['x','y']],centers))
D=[]; thumb=im.copy()
for i,p in enumerate(P):
 id='CD1-H%02d'%(i+1)
 coverage0=p.intersection(cap).area
 old=int(np.argmin(cdist(prior[['x','y']],centers)[:,i]))+1 if coverage0>0 and np.min(cdist(prior[['x','y']],centers)[:,i])<130 else None
 shift=None if not old else prior.iloc[old-1][['dx_um','dy_um']].astype(int).tolist()
 coverage=round(100*p.intersection(cap).area/p.area,1)
 D.append(dict(id=id,prior=old,test=shift,coverage=coverage,poly=L[i]))
 print(id,old,centers[i].round(),coverage,round(p.area))
 cv.polylines(thumb,[np.int32(L[i])],True,(0,255,255),2)
payload=dict(roi=D,edge=edge.tolist(),genes=genes,dots=dots,trace=xy(np.arange(0,d[-1],15),0).tolist(),um=1.3982161097779933)
Path('data.json').write_text(json.dumps(payload,separators=(',',':')))
cv.imwrite('outlines.jpg',thumb)
