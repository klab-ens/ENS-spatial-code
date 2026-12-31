"""Fit published projective transforms and audit the separate field translations."""
import gzip,io,functools
from native import *
def project(h,x):
 v=np.c_[x,np.ones(len(x))]@np.asarray(h).T
 return v[:,:2]/v[:,2:]
class Slide:
 def __init__(self,path):
  self.f=path.open('rb')
  self.i=json.loads(self.block(json.loads(self.f.read(4096).split(b'\0')[0])['indexBlock']))
  self.tiles=self.i['SpatialImageTiles'][0]
  self.uuid=self.i['SpatialImages'][0]['Uuid']
  check(self.tiles['ParentUuid']==self.uuid and self.tiles['TileSize']==512 and self.tiles['TileOverlap']==1,'Image identity')
  self.top=max(int(k.split('/')[0]) for k in self.tiles['Tiles'])
 def block(self,b):
  self.f.seek(b['Start']);d=self.f.read(b['End']-b['Start'])
  return gzip.decompress(d) if b['CompressionType']==1 else d
 @functools.lru_cache(80)
 def tile(self,x,y):
  from PIL import Image
  key=f'{self.top}/{x}_{y}.png'
  tile=Image.open(io.BytesIO(self.block(self.tiles['Tiles'][key]))).convert('RGB')
  a,b=int(x>0),int(y>0)
  return tile.crop((a,b,a+512,b+512))
 def crop(self,l,t,w,h):
  from PIL import Image
  im=Image.new('RGB',(w,h))
  for j in range(t//512,(t+h-1)//512+1):
   for i in range(l//512,(l+w-1)//512+1):im.paste(self.tile(i,j),(512*i-l,512*j-t))
  return im
 def fit(self):
  m=self.i['Matrices'][0];s=self.i['Projections'][1]
  check(s['ParentUuid']==m['Uuid'] and self.i['SpatialImages'][0]['ParentUuid']==s['Uuid'],'Projection identity')
  b=m['Barcodes'];codes=np.frombuffer(self.block(b),'S%d'%b['ArrayWidth']).astype(str)
  xy=np.array([(int(z[14:19]),int(z[8:13])) for z in codes])
  check(len(codes)==len(set(codes)) and all(z==f's_008um_{r:05d}_{c:05d}-1' for z,(c,r) in zip(codes,xy)),'Barcodes')
  X,Y,_=np.frombuffer(gzip.decompress(self.block(s['Matrix'])),'<f8').reshape(s['Dims'])
  c,r=xy[::10].T;x,y=X[::10],Y[::10];u=np.c_[c,r,np.ones(len(c))];z=np.zeros_like(u)
  a=np.vstack([np.c_[u,z,-x*c,-x*r],np.c_[z,u,-y*c,-y*r]])
  h=np.r_[np.linalg.lstsq(a,np.r_[x,y],rcond=None)[0],1].reshape(3,3)
  err=np.linalg.norm(project(h,xy)-np.c_[X,Y],axis=1)
  return h@[[.25,0,-.375],[0,.25,-.375],[0,0,1]],float(err[np.arange(len(xy))%10!=0].max())
def locate(base,a):
 matches=list(base.rglob(a+'*.cloupe'))
 check(len(matches)==1,'Expected one Cloupe file for '+a)
 return matches[0]
if __name__=='__main__':
 ap=argparse.ArgumentParser()
 for k in ('inputs','slides','output'):ap.add_argument(k,type=Path)
 args=ap.parse_args();args.output.mkdir()
 regs=read(args.inputs/'geometry.json');gg=rows(args.inputs/'04_Master_Datasets/Master_Ganglia.csv')
 for a in sorted(set(r['array'] for r in gg)):
  path=locate(args.slides,a);cfg=read(Path(__file__).parent/'counts'/(a+'.json'))
  with path.open('rb') as f:check(hashlib.file_digest(f,'sha256').hexdigest()==cfg['deposited_cloupe_sha256'],a)
  slide=Slide(path);h,err=slide.fit();stats={}
  for row in gg:
   if row['array']!=a:continue
   t=row['region'];reg=next(z for z in regs if z['region']==t)
   dx,dy=reg['offset'];check(slide.uuid==row['image_uuid'] and reg['mouse']==row['mouse'] and [dx,dy]==[float(row['dx_um']),float(row['dy_um'])],t)
   model=h@[[1,0,dx/2],[0,1,dy/2],[0,0,1]]
   corners=np.array([[0,0],[3349,0],[0,3349],[3349,3349],[1675,1675]])
   gap=np.linalg.norm(project(model,corners)-project(reg['effective_H2'],corners),axis=1)
   stats[t]=dict(offset_um=[dx,dy],max_anchor_error_px=float(gap.max()),fitted_H2=model.tolist())
  print(a,len(stats),err,max(v['max_anchor_error_px'] for v in stats.values()),flush=True)
  (args.output/(a+'.json')).write_text(json.dumps(dict(array=a,image=slide.uuid,H2=h.tolist(),heldout_max_px=err,regions=stats),indent=2))
