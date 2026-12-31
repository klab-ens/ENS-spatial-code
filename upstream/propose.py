"""Optional fresh StarDist proposals. No decisions are inherited from the study."""
import tempfile,subprocess
from pathlib import Path
import numpy as np
import tifffile,shapely as sh,onnxruntime as ort
from PIL import Image
from cellranger.spatial import tiffer
from cellranger.spatial.stardist.model2d import StarDist2D
from cellranger.spatial.stardist.prepare import MinMaxNormalizer
from cellranger.spatial.stardist.stardist_utils import STARDIST_DEFAULT_MODEL_PATH,STARDIST_DEFAULT_MODEL_NAME,STARDIST_TILE_SIZE
opt=ort.SessionOptions();opt.intra_op_num_threads=4;opt.inter_op_num_threads=1
model=StarDist2D(None,name=None,basedir=Path(STARDIST_DEFAULT_MODEL_PATH)/STARDIST_DEFAULT_MODEL_NAME,onnx_session_opts=opt)
def proposals(slide,roi,arr,key):
 n=300 if arr=='GSM9134410' else 1024
 w=1000 if n==300 else n
 origin=np.rint((roi.max(0)+roi.min(0))/2-n/2).astype(int)
 if not ((roi>origin)&(roi<origin+n)).all():raise ValueError('Outline exceeds single segmentation crop')
 im=slide.crop(*origin.tolist(),n,n)
 if w!=n:im=im.resize((w,w),Image.Resampling.BICUBIC)
 with tempfile.TemporaryDirectory() as tmp:
  p=Path(tmp);(p/'norm').mkdir()
  tifffile.imwrite(p/'HE.tif',np.asarray(im),photometric='rgb')
  subprocess.run([str(tiffer._TIFFER_PATH),'normalize',str(p/'HE.tif'),str(p/'norm')],check=True)
  x=tifffile.imread(p/'norm/HE.tif')
 nt=w//STARDIST_TILE_SIZE+1
 _,pol=model.predict_instances(x,axes='YXC',normalizer=MinMaxNormalizer(),n_tiles=(nt,nt,1))
 items=[];region=sh.Polygon(roi)
 for i,t in enumerate(pol['coord'],1):
  q=sh.Polygon((t[::-1].T.astype(float)+.5)*(n/w)-.5+origin)
  if not q.intersects(region):continue
  if not q.is_valid:raise ValueError('Invalid proposal')
  items.append(dict(uid=f'{arr}:candidate_nucleus:reproposal:{key}:{i:05d}',label=str(i),points=list(q.exterior.coords)[:-1]))
 return items
