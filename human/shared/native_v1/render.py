import sys,gzip,json
from pathlib import Path
gsm,run,probe,ref,work,mode=sys.argv[1:]
p=Path(probe)
w=Path(work)
genes=set()
seq=set()
for l in p.open():
 a=l.strip().split(',')
 if len(a)>3 and a[3]=='TRUE':
  genes.add(a[0]);seq.add(a[1])
with gzip.open(next(Path('../HE_review_v1/inputs').glob(gsm+'_*features.tsv.gz')),'rt') as f:
 ids={l.split('\t')[0] for l in f}
assert genes==ids and len(ids)==18085
fq=w/'fastq'
fq.mkdir()
if mode=='count':
 assert 'GRCh38' in json.loads((Path(ref)/'reference.json').read_text())['genomes']
 rc=str.maketrans('ACGT','TGCA')
 seq|={s.translate(rc)[::-1] for s in seq}
 scores={}
 for path in sorted(Path(run).glob(run+'_*.fastq.gz')):
  with gzip.open(path,'rt') as f:
   hits=0
   for _ in range(10000):
    assert next(f).startswith('@'+run)
    read=next(f).strip();next(f);next(f)
    assert len(read)>=50
    hits+=read[:50] in seq
   scores[path]=hits
 print('First 10000 probe matches',scores,flush=True)
 assert len(scores)==2
 r1,r2=sorted(scores,key=scores.get)
 if scores[r2]<100 or scores[r2]<=10*scores[r1]:raise ValueError('Check read roles manually')
 for i,path in enumerate([r1,r2],1):
  (fq/f'{run}_S1_R{i}_001.fastq.gz').symlink_to(path.resolve())
s=Path('human.mro.in').read_text().replace('ARRAY_full_reads',gsm+'_full_reads').replace('RUNID',run)
for k,v in dict(reference_path=ref,probe_set=p,read_path=fq).items():
 s=s.replace('"__'+k+'__"',json.dumps(str(Path(v).resolve())))
(w/'invocation.mro').write_text(s)
