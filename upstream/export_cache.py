import sys
from pathlib import Path as P
sys.path.insert(0,'shared/uncapped_D0_D3_v1/code')
from base import *
out=P(sys.argv[1]);out.mkdir()
spec={}
for m in rows(P('shared/GSE303705_MEN_NEN_v1.5/04_Master_Datasets/Processed_mice.csv')):
 mid=m['mouse'];k=int(mid[1:]);d=P('animals')/m['animal']/m['day']/'analyses'
 src=d/('uncapped_ganglia_v1' if m['day']=='D5' else 'uncapped_D0_D3_v1')
 q=d/'registration_ganglia_v1/run01'
 mask=setup(k)[2] if k==11 else np.load(q/'mask.npy')
 z=read(src/'genes.json');pt=np.load(src/'extended.npy')
 assert mask.ravel()[pt[:,0]].all()
 np.savez_compressed(out/(mid+'.npz'),membership=np.packbits(mask),points=pt)
 spec[mid]=dict(day=m['day'],array=m['array'],animal=m['animal'],native_sha256=z['hash'],markers=z['genes'],feature_ids=z['ids'],marker_sha256=hashlib.sha256(pt.astype('<i4').tobytes()).hexdigest(),membership_sha256=hashlib.sha256(np.packbits(mask).tobytes()).hexdigest())
 if k!=11:spec[mid]['initial']=[[int(r['col']),int(r['row']),float(r['score'])] for r in rows(q/'candidates.tsv','\t')]
 print(mid,pt.shape,flush=True)
put(out/'specimens.json',spec)
