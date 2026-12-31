"""Recalculate spatial eligibility, ownership, counts and strict calls on locked reviewed regions."""
import numpy as np,shapely as s,pyarrow.parquet as pq,scipy.sparse as sp
import csv,json,sys,collections,shutil
from pathlib import Path as P
src,dest=map(P,sys.argv[1:])
D=src/'04_Master_Datasets';dest.mkdir()
def rows(k):return list(csv.DictReader((D/(k+'.csv')).open()))
def save(k,a):
 with (dest/(k+'.csv')).open('x') as h:
  w=csv.DictWriter(h,a[0]);w.writeheader();w.writerows(a)
def proj(H,x):
 y=(H@np.column_stack([x,np.ones(len(x))]).T).T
 return y[:,:2]/y[:,2,None]
def physical(t,geom):
 return s.transform(s.geometry.shape(geom),lambda x:proj(np.linalg.inv(t["inverse_source"]),x)*2+1-t["subtract_um"])
cells=rows('Cellular_masks');features=rows('Features')
I={v['source_uid']:i for i,v in enumerate(cells)};J={v['feature_id']:i for i,v in enumerate(features)}
A=rows('All_positions');index={v['position']:i for i,v in enumerate(A)}
assert len(index)==len(A) and len(I)==len(cells) and len(J)==len(features)
groups=collections.defaultdict(list);by={};result={};audit=[];all_masks=set()
for r in json.loads((src/'geometry.json').read_text()):
 groups[r['group']].append(r);by[r['region']]=r['group']
selected=collections.defaultdict(list)
for row in A:selected[by[row['source_regions'].split('|')[0]]].append(row)
for key,regs in groups.items():
 a=selected[key];polys={};parts=[];maskids=set()
 for t in regs:
  H=np.array(t['effective_H2'])
  parts.append(physical(t,t['roi']))
  maskids.update(t['accepted'])
  for u,g in {**t['accepted'],**t['context']}.items():polys[u]=physical(t,g)
  assert np.allclose(H,regs[0]['effective_H2'])
 assert not maskids & all_masks
 all_masks.update(maskids)
 roi=s.union_all(parts)
 grid=np.array([list(map(int,z['position'].split('-')[0].split('_')[-2:]))[::-1] for z in a])
 assert all(z['parent']==f"{z['array']}:8um_bin:s_008um_{y//4:05d}_{x//4:05d}-1" for z,(x,y) in zip(a,grid))
 xy=proj(H,grid);err=np.linalg.norm(xy-np.array([[z['x_px'],z['y_px']] for z in a],float),axis=1)
 pts=s.points(2*grid+1);inside=s.contains(roi,pts)
 ids=[u for u,p in polys.items() if p.distance(roi)<=3]
 dist=s.distance(np.array([polys[u] for u in ids],object)[:,None],pts)
 changes=0
 for j,z in enumerate(a):
  can=sorted((dist[k,j],ids[k]) for k in np.flatnonzero(dist[:,j]<=3))
  owner=''
  if z['membership_agreed']!='True':reason='membership_excluded'
  elif not can:reason='outside_radius'
  elif len(can)>1 and can[0][0]==can[1][0]:reason='tie'
  elif can[0][1] not in maskids:reason='context'
  else:reason='accepted';owner=can[0][1]
  changes+=int((owner,reason)!=(z['owner'],z['reason']))
  result[z['position']]=(owner,reason)
 audit.append(dict(mouse=regs[0]['mouse'],field=key,n=len(a),changed=changes,outside=int(sum(~inside)),max_pixel_error=max(err)))
 if changes or not inside.all() or max(err)>1e-6:print(audit[-1])
save('geometry_audit',audit)
assert all_masks==set(I) and set(result)==set(index)
Y=sp.csr_matrix((len(I),len(J)),dtype=np.int64);total=np.zeros(len(A),np.int64)
for b in pq.ParquetFile(D/'Master_Spatial_Transcripts.parquet').iter_batches(batch_size=65536,columns=['position','feature_id','raw_UMIs']):
 t=b.to_pydict();idx=np.array([index[x] for x in t['position']]);val=np.array(t['raw_UMIs'],np.int64)
 np.add.at(total,idx,val)
 i=np.array([I.get(result[p][0],-1) for p in t['position']]);j=np.array([J[x] for x in t['feature_id']]);ok=i>=0
 Y+=sp.coo_matrix((val[ok],(i[ok],j[ok])),shape=Y.shape).tocsr()
assert np.array_equal(total,[int(z['UMIs']) for z in A])
X=sp.load_npz(D/'Nuclei_by_gene.npz')
panel='Dcn Aebp1 Wnt5a C3 Gas6 Fmo2 Bcam'.split()
neur='Tubb2b Tubb3 Tubb4a Uchl1 Elavl2 Elavl3 Elavl4 Stmn2 Pde10a'.split()
genes=[r['gene'] for r in features]
assert all(genes.count(g)==1 for g in panel+neur)
n=Y[:,[genes.index(g) for g in panel]].getnnz(axis=1)
ne=Y[:,[genes.index(g) for g in neur]].sum(1).A1
classes=['NEN' if k==0 else 'MEN' if k>=2 else 'one_marker_unclassified' for k in n]
summary=dict(positions=len(A),groups=len(audit),masks=len(I),assigned=int(Y.sum()),mismatched_entries=(X!=Y).nnz,changed_calls=sum(q!=r['conditional_call'] for q,r in zip(classes,cells)),changed_positions=sum(z['changed'] for z in audit),outside=sum(z['outside'] for z in audit),max_pixel_error=max(z['max_pixel_error'] for z in audit))
print(summary);(dest/'checks.json').write_text(json.dumps(summary,indent=2))
assert not any(summary[k] for k in ['mismatched_entries','changed_calls','changed_positions','outside'])
for j,z in enumerate(cells):
 assert int(z['neuronal_UMIs'])==ne[j] and int(z['distinct_MEN'])==n[j]
 z.update(conditional_call=classes[j],distinct_MEN=n[j],neuronal_UMIs=ne[j],UMIs=Y[j].sum())
save('Cellular_masks',cells)
for z in A:z['owner'],z['reason']=result[z['position']]
save('All_positions',A)
for k in ['Features.csv','Processed_mice.csv','Master_Ganglia.csv']:shutil.copyfile(D/k,dest/k)
sp.save_npz(dest/'Nuclei_by_gene.npz',Y)
regions=rows('Master_Ganglia');markers=[];groups=[]
for k in ['D0','D1+D2','D3','D5','All']:
 ids=[j for j,x in enumerate(cells) if k in ('All',x['cohort'])]
 cc=[cells[j] for j in ids];lib=np.array([int(x['UMIs']) for x in cc]);calls=collections.Counter(x['conditional_call'] for x in cc)
 groups.append(dict(cohort=k,mice=len({x['mouse'] for x in cc}),regions=sum(k in ('All',x['cohort']) for x in regions),masks=len(cc),MEN=calls['MEN'],NEN=calls['NEN'],one=calls['one_marker_unclassified'],UMIs=lib.sum(),median=np.median(lib),neur_positive=sum(int(x['neuronal_UMIs'])>0 for x in cc),no_UMIs=sum(lib==0)))
for k in ['D0','D1+D2','D3','All','D5']:
 for cl in ['MEN','NEN','one_marker_unclassified']:
  sel=[j for j,x in enumerate(cells) if k in ('All',x['cohort']) and x['conditional_call']==cl]
  sub=Y[sel]
  item=dict(cohort=k,call=cl,masks=len(sel),UMIs=sub.sum())
  for g in 'Snap25 Elavl2 Elavl3 Elavl4 Dcn Gas6 Grem1 Gpx3 Igfbp7 Uchl1'.split():item[g]=sub[:,genes.index(g)].nnz
  item['any_Elavl234']=sum(sub[:,[genes.index(g) for g in ['Elavl2','Elavl3','Elavl4']]].getnnz(axis=1)>0)
  markers.append(item)
save('Cohorts',groups);save('Marker_detection',markers)
