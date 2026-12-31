"""Render one archived joint count and link only the reads selected in the original run."""
import argparse,hashlib,json,os
from pathlib import Path
here=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument('array',choices=sorted(p.stem for p in here.glob('GSM*.json')))
for key in ('fastq','ref','sr','work'):ap.add_argument(key,type=lambda x:Path(x).resolve())
ap.add_argument('--compile-only',action='store_true')
a=ap.parse_args()
cfg=json.loads((here/(a.array+'.json')).read_text())
probe=a.sr/'external/tenx_feature_references/targeted_panels/Visium_Mouse_Transcriptome_Probe_Set_v2.0_mm10-2020-A.csv'
def check(p,want):
 with p.open('rb') as f:actual=hashlib.file_digest(f,'sha256').hexdigest()
 if actual!=want:raise ValueError(f'Input hash mismatch for {p}')
check(probe,cfg['probe_set_sha256']);check(a.ref/'reference.json',cfg['reference_json_sha256'])
fq=a.work/'fastq';fq.mkdir()
for r in cfg['files']:
 p=a.fastq/a.array/r['run']/r['name']
 if not a.compile_only:
  if p.stat().st_size!=r['bytes']:raise ValueError(p)
  check(p,r['sha256'])
  (fq/f"{r['run']}_S1_{r['role']}_001.fastq.gz").symlink_to(p)
s=(here/(a.array+'.mro.in')).read_text()
for k,v in dict(reference_path=a.ref,probe_set=probe,read_path=fq).items():
 s=s.replace('"__'+k+'__"',json.dumps(str(v)))
(a.work/'invocation.mro').write_text(s)
(a.work/'inputs.json').write_text(json.dumps(dict(config=cfg,compile_only=a.compile_only),indent=2))
