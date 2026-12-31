"""Replay both uncapped candidate lists in native array micrometers."""
from native import read,getmask,check,digest,Path,np,csv,argparse
from scipy.spatial import cKDTree
def save(p,rows):
 with p.open('x') as h:
  w=csv.DictWriter(h,rows[0]);w.writeheader();w.writerows(rows)
ap=argparse.ArgumentParser()
ap.add_argument('spatial',type=Path);ap.add_argument('out',type=Path)
ap.add_argument('--mouse',action='append');ap.add_argument('--native',type=Path)
args=ap.parse_args();out=args.out;out.mkdir()
spec=read(args.spatial/'specimens.json')
for mid in args.mouse or spec:
  m=spec[mid];k=int(mid[1:]);arr=m['array'];mask=getmask(args.spatial,mid,m)
  pt=np.load(args.native/(mid+'.npy')) if args.native else np.load(args.spatial/(mid+'.npz'))['points']
  check(digest(pt.astype('<i4'))==m['marker_sha256'],mid)
  p,gene,u=pt.T;xy=np.c_[p%3350,p//3350]*2
  assert mask.ravel()[p].all()
  ix=np.flatnonzero((gene<27)&~np.isin(gene,[13,25]));orig=ix[gene[ix]<9]
  def counts(I,C,r,n):
   tree=cKDTree(xy[I]);return np.array([np.bincount(gene[I[j]],u[I[j]],minlength=n) for j in tree.query_ball_point(C,r)]).astype(int)
  def choose(C,s,r):
   valid=np.ones(len(C),bool);tree=cKDTree(C);keep=[]
   for j in np.argsort(-s,kind='stable'):
    if valid[j] and s[j]>0:keep.append(j);valid[tree.query_ball_point(C[j],r-.000001)]=False
   return C[keep],s[keep]
  A,S=choose(xy[orig],np.log1p(counts(orig,xy[orig],36,9)).sum(1),130)
  for j,(col,row,score) in enumerate(m.get("initial",[])):
   check(np.array_equal(A[j],[2*col,2*row]) and abs(S[j]-score)<1e-8,mid+" original capped screen")
  C=np.unique(xy[ix],axis=0);scores=[]
  for radius in [14,26,36]:
   V=counts(ix,C,radius,27);scores.append(np.sqrt(np.log1p(V[:,:9]).sum(1)*np.log1p(V[:,9:]).sum(1)))
  B,T=choose(C,np.mean(scores,0),40)
  save(out/(mid+'.csv'),[dict(mouse=k,array=arr,day=spec[mid]['day'],method=m,rank=j+1,x=x,y=y,score=s,source_uid=f'{arr}:2um_position:s_002um_{y//2:05d}_{x//2:05d}-1') for m,cc,sc in [('core',A,S),('joint',B,T)] for j,((x,y),s) in enumerate(zip(cc,sc))])
  print(mid,len(A),len(B),flush=True)
