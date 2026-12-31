import json,base64,io,glob,csv
from PIL import Image,ImageDraw
from pathlib import Path
import shapely as sh
D=json.load(open('cells.json'))
def encode(im):
 b=io.BytesIO();im.save(b,format='PNG');return 'data:image/png;base64,'+base64.b64encode(b.getvalue()).decode()
im=Image.open('../../../shared/HE_review_v1/GSM9106294_CD2.png')
D['overview']=encode(im.resize((258,300)))
out=Image.new('RGB',(900,600))
with open('regions.csv','w') as f:
 w=csv.writer(f);w.writerow(['ROI','X_um','Y_um','coverage_pct','proposals','cross_boundary','overlap_pairs'])
 for r in D['roi']:
  g=sh.Polygon(r['poly']);x,y=map(round,g.centroid.coords[0]);r['origin']=[x-245,y-245];r['img']=encode(im.crop((x-245,y-245,x+245,y+245)))
  masks=[sh.Polygon(q['p']) for q in r['cells']]
  w.writerow([r['id'],r['dx'],r['dy'],r['coverage'],len(masks),sum(not g.covers(p) for p in masks),sum(p.intersects(v) for j,p in enumerate(masks) for v in masks[:j])])
  if D['roi'].index(r)<6:
   j=D['roi'].index(r);tile=im.crop((x-50,y-50,x+50,y+50)).resize((300,300))
   draw=ImageDraw.Draw(tile)
   for p in [g]+masks:draw.line([((a-x+50)*3,(b-y+50)*3) for a,b in p.exterior.coords],fill='yellow' if p==g else 'white',width=2)
   out.paste(tile,(j%3*300,j//3*300))
out.save('preview.jpg',quality=95)
prior=Path('../HE_search_v1/code/editor.html').read_text();validate=prior[prior.index('function valid('):prior.index('function push()')]
Path('CD2-cellular-editor.html').write_text(Path('code/template.html').read_text().replace('VALIDATE',validate).replace('PAYLOAD',json.dumps(D,separators=(',',':'))))
