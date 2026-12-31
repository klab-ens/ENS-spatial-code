"""Regenerate two independent draft editors from approved full-resolution contours."""
from register import *
from PIL import Image
import base64
from scipy.spatial import cKDTree
templates=Path(__file__).parent/'editors'
def encode(im,fmt):
 b=io.BytesIO();im.save(b,fmt,quality=96)
 return base64.b64encode(b.getvalue()).decode()
def js(x):return json.dumps(x,separators=(',',':')).replace('<',r'\u003c')
def build(mid,slide,fields,spec,geo,spatial,out,propose=False):
 m=spec[mid];data=np.load(spatial/(mid+'.npz'))['points']
 check(digest(data)==m['marker_sha256'],mid)
 pos,gene,count=data.T;xy=np.c_[pos%3350,pos//3350];tree=cKDTree(xy)
 cells=[];bounds=[];serial=1
 for f in fields:
  key=f['region'];t=geo[key];mp=float(f['um_per_pixel'])
  check(t['mouse']==mid and slide.uuid==f['image_uuid'] and f['animal']==m['animal'] and f['array']==m['array'] and f['day']==m['day'],key)
  h=np.asarray(t['effective_H2']);roi=np.array(t['roi']['coordinates'][0][:-1])
  items=[]
  for uid,shape in t['accepted'].items():
   check(uid.startswith(m['array']+':'),uid)
   label=uid.split(':')[-1]
   if label.startswith('+'):serial=max(serial,int(label[1:])+1)
   items.append(dict(uid=uid,label=label,points=shape['coordinates'][0][:-1]))
  if propose:
   from propose import proposals
   items=proposals(slide,roi,m['array'],key)
  vertices=np.vstack([roi]+[q['points'] for q in items]);lo=vertices.min(0);hi=vertices.max(0)
  width=int(np.ceil(max(max(hi-lo)+60/mp,140/mp)))
  x0,y0=np.floor((hi+lo-width)/2).astype(int).tolist()
  im=slide.crop(x0,y0,width,width)
  meta=dict(id=key,array_id=m['array'],animal_id=m['animal'],timepoint=m['day'],image_uuid=slide.uuid,offset_um=t['offset'],unit='fullres_image_px')
  corners=project(np.linalg.inv(h),[[x0,y0],[x0+width,y0],[x0+width,y0+width],[x0,y0+width]])
  center=corners.mean(0);ix=tree.query_ball_point(center,np.linalg.norm(corners-center,axis=1).max()+1)
  px=project(h,xy[ix]);spots={};points=[]
  factor=width/400
  for j,(x,y) in zip(ix,px):
   a=int(gene[j]);u=int(count[j])
   if not (x0-.5<=x<x0+width-.5 and y0-.5<=y<y0+width-.5) or a>=31 or a in [13,25]:continue
   points.append([(x-x0+.5)/factor-.5,(y-y0+.5)/factor-.5,a,u])
   if a<9:
    col,row=map(int,xy[j]);spots.setdefault((col,row),[x,y,row,col,[0]*9])[4][a]+=u
  cells.append(dict(id=key,meta=meta,items=items,left=x0-.5,top=y0-.5,w=width,h=width,mpp=mp,roi=roi.tolist(),spots=list(spots.values()),img=encode(im,'PNG')))
  mat=[[factor,0,x0-.5+.5*factor],[0,factor,y0-.5+.5*factor],[0,0,1]]
  draft=project(np.linalg.inv(mat),roi)
  check(np.allclose(project(mat,draft),roi,atol=1e-7,rtol=0),key)
  bounds.append(dict(id=key,animal=m['animal'],day=m['day'],meta=meta,mpp=mp*factor,H=mat,dx=t['offset'][0],dy=t['offset'][1],draft=draft.tolist(),existing=[],genes=m['markers'][:31],points=points,tile=encode(im,'JPEG')))
 token=lambda a:hashlib.sha256(js(a).encode()).hexdigest()
 for typ in ['cells','boundaries']:
  s=(templates/(typ+'.html')).read_text().replace('__MOUSE__',mid).replace('__COUNT__',str(len(fields)))
  if typ=='cells':s=s.replace('__PAYLOAD__',js(dict(regions=cells,genes=m['markers'][:9],token=token(cells),next=serial)))
  else:s=s.replace('HASH_HERE',token(bounds)).replace('DATA_HERE',js(bounds))
  (out/(mid+'-'+typ+'.html')).write_text(s)
 print(mid,len(fields),sum(len(q['items']) for q in cells),sum(len(q['spots']) for q in cells),flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser()
 for k in ('inputs','spatial','slides','output'):ap.add_argument(k,type=Path)
 ap.add_argument('--propose',action='store_true')
 ap.add_argument('--field',action='append')
 ap.add_argument('--boundaries',type=Path,help='Accepted boundary edits exported from this editor')
 ap.add_argument('--mouse',action='append');a=ap.parse_args();a.output.mkdir()
 spec=read(a.spatial/'specimens.json');gg=rows(a.inputs/'04_Master_Datasets/Master_Ganglia.csv')
 geo={t['region']:t for t in read(a.inputs/'geometry.json')}
 if a.boundaries:
  check(a.propose,'New boundaries require --propose')
  import shapely as sh
  edits={}
  for f in read(a.boundaries)['features']:
   p=f['properties'];key=p['id']
   if p['review_decision']!='accepted':continue
   check(key in geo and key not in edits and p['outline_index']==1,'One approved outline per field is supported')
   row=next(x for x in gg if x['region']==key)
   for name,col in [('array_id','array'),('animal_id','animal'),('timepoint','day'),('image_uuid','image_uuid')]:check(p[name]==row[col],key)
   q=sh.geometry.shape(f['geometry'])
   check(p['offset_um']==geo[key]['offset'] and q.geom_type=='Polygon' and not q.interiors and q.is_valid and q.area>0,key)
   edits[key]=q;geo[key]['roi']=f['geometry']
  gg=[x for x in gg if x['region'] in edits]
 if a.field:gg=[x for x in gg if x['region'] in a.field]
 if a.mouse:gg=[x for x in gg if x['mouse'] in a.mouse]
 check(len(gg)>0,'No matching fields')
 for arr in sorted(set(v['array'] for v in spec.values())):
  mice=[mid for mid in a.mouse or spec if spec[mid]['array']==arr and any(f['mouse']==mid for f in gg)]
  if not mice:continue
  slide=Slide(locate(a.slides,arr))
  for mid in mice:build(mid,slide,[f for f in gg if f['mouse']==mid],spec,geo,a.spatial,a.output,a.propose)
  slide.f.close()
