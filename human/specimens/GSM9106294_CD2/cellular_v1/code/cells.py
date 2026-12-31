import json,hashlib,sys
from pathlib import Path
import shapely as sh,numpy as np
from PIL import Image
from propose import proposals
a=Path('CD2-approved.geojson')
F=json.loads(a.read_text())
D=json.load(open('../HE_search_v1/data.json'))
assert F['sample']=='GSM9106294' and len(F['features'])==len(D['roi']) and F['um_per_pixel']==D['um']
D['hash']=hashlib.sha256(a.read_bytes()).hexdigest()
im=Image.open('../../../shared/HE_review_v1/GSM9106294_CD2.png')
assert im.size==(5148,6000)
print(sys.version)
count=0
for r,f in zip(D['roi'],F['features']):
 p=f['properties'];assert p['status']=='Accept' and r['id']==p['id'] and r['poly']==f['geometry']['coordinates'][0][:-1]
 dx,dy=p['dx_um'],p['dy_um']
 edge=np.asarray(D['edge'])+[dx/D['um'],dy/D['um']]
 g=sh.Polygon(r['poly'])
 r.update(dx=dx,dy=dy,cells=[],coverage=round(100*g.intersection(sh.Polygon(edge)).area/g.area,2))
 del r['test']
 for q in proposals(im,np.array(r['poly']),'GSM9106294',r['id']):
  poly=sh.Polygon(q['points']).simplify(.25)
  v=np.round(poly.exterior.coords[:-1],3).tolist()
  assert sh.Polygon(v).is_valid
  count+=1
  r['cells'].append(dict(id=count,p=v,status='Pending'))
 print(r['id'],dx,dy,r['coverage'],len(r['cells']))
print(count)
json.dump(D,open('cells.json','w'),separators=(',',':'))
