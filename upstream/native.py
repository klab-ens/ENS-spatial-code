"""Cross-check native H5s against all retained spatial data, then re-extract markers."""
from pathlib import Path
import hashlib,csv,json,argparse
import h5py,numpy as np,pyarrow.parquet as pq
def check(x,msg):
 if not x:raise ValueError(msg)
def read(p):return json.loads(p.read_text())
def rows(p):return list(csv.DictReader(p.open()))
def digest(x):return hashlib.sha256(x.tobytes()).hexdigest()
def getmask(src,k,m):
 a=np.load(src/(k+'.npz'))['membership']
 check(digest(a)==m['membership_sha256'],k)
 return np.unpackbits(a,count=3350**2).astype(bool)
def native(args):
 spec=read(args.spatial/'specimens.json');sel={k:m for k,m in spec.items() if m['array']==args.array}
 check(bool(sel),'Unknown array')
 dest=args.output;dest.mkdir()
 d=args.inputs/'04_Master_Datasets'
 feat=[r['feature_id'] for r in rows(d/'Features.csv')]
 pos={r['position']:r for r in rows(d/'All_positions.csv') if r['array']==args.array}
 masks={k:getmask(args.spatial,k,m) for k,m in sel.items()}
 g=h5py.File(args.h5,'r')['matrix']
 check(list(g['shape'][:])==[len(feat),3350**2] and list(g['features/id'][:].astype(str))==feat,'Feature order or grid mismatch')
 ids=next(iter(sel.values()))['feature_ids']
 check(all(m['feature_ids']==ids for m in sel.values()),'Marker mismatch')
 lut=np.full(len(feat),-1,dtype='i4');lut[[feat.index(i) for i in ids]]=np.arange(len(ids))
 ptr=g['indptr'][:];indices=g['indices'];val=g['data']
 check(ptr[0]==0 and ptr[-1]==len(val)==len(indices) and np.all(ptr[1:]>=ptr[:-1]) and val.dtype.kind in 'iu','Invalid CSC')
 indices_by_pos={}
 for uid,r in pos.items():
  b=uid.split(':')[-1];y,x=int(b[8:13]),int(b[14:19]);i=y*3350+x
  check(uid==args.array+':2um_position:'+b and b==f's_002um_{y:05d}_{x:05d}-1' and (masks[r['mouse']][i]==(r['membership_agreed']=='True')),uid)
  indices_by_pos[i]=uid
 grid=sorted(indices_by_pos);expected={}
 for batch in pq.ParquetFile(d/'Master_Spatial_Transcripts.parquet').iter_batches(columns=['position','feature_id','raw_UMIs']):
  for p,gene,v in zip(*batch.to_pydict().values()):
   if p in pos:expected[p,gene]=v
 points={k:[] for k in sel};total=0
 for a in range(0,3350**2,48*3350):
  e=min(a+48*3350,3350**2);q=ptr[a:e+1];sl=slice(q[0],q[-1])
  ix=indices[sl];v=val[sl]
  check(np.all(v>=0) and np.all(ix>=0) and np.all(ix<len(feat)),'Invalid sparse entry')
  total+=int(v.sum());markers=lut[ix];hits=np.flatnonzero(markers>=0);col=np.searchsorted(q,hits+int(q[0]),side='right')-1+a
  for k in sel:
   p=masks[k][col];points[k].append(np.column_stack([col[p],markers[hits[p]],v[hits[p]]]).astype('<i4'))
  for i in grid:
   if not a<=i<e:continue
   uid=indices_by_pos[i];sl=slice(int(ptr[i]-q[0]),int(ptr[i+1]-q[0]))
   check(g['barcodes'][i].decode()==uid.split(':')[-1] and int(v[sl].sum())==int(pos[uid]['UMIs']),uid)
   for j,count in zip(ix[sl],v[sl]):check(expected.pop((uid,feat[j]),None)==int(count),uid)
 check(not expected and total==int(__import__('os').environ['EXPECTED_NATIVE_UMIS']),'Counts differ')
 for k in sel:
  data=np.vstack(points[k]);check(digest(data)==sel[k]['marker_sha256'],k+' marker values differ')
  np.save(dest/(k+'.npy'),data)
 result=dict(array=args.array,UMIs=total,verified_positions=len(grid),mice=list(sel))
 (dest/'checks.json').write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('array')
 for k in ('h5','inputs','spatial','output'):ap.add_argument(k,type=Path)
 native(ap.parse_args())
