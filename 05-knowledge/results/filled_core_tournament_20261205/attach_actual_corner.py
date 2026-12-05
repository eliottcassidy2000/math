"""Attach the marked corner by inserting a relative two-stage collar on C."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import json,sys
from caps import product
from marked_bars_45_67 import audit,bd
def kt(xs):return tuple(sorted(xs))
def one(v):return ((v,Q(1)),)
def center(f):return tuple((v,Q(1,len(f))) for v in f)
def view(path):return json.loads(Path(path).read_text())
def mesh(M,parents,corner):
 # Start with vertex labels in overlay order, shared with filling.
 refined={}
 via_face=defaultdict(list)
 edge_splits=defaultdict(dict)
 for tri in corner['triangles']:
  t=parents[tri['target_ideal_corner'][0]]
  new=[]
  for oid,coord in zip(tri['vertices'],tri['target_barycentric']):
   V=kt((v,Q(w)) for v,w in zip(t,coord) if Q(w))
   if V in refined:assert refined[V]==oid
   refined[V]=oid;new.append(oid)
   if len(V)==2:
    e=tuple(v for v,_ in V);edge_splits[e][V[1][1]]=oid
  via_face[kt(t)].append(kt(new))
 assert set(refined.values())==set(range(len(corner['vertices'])))
 def num(p):return refined.setdefault(p,len(refined))
 high=dict(via_face)
 def refine(f):
  if f in high:return high[f]
  if len(f)==1: ans=[(num(one(f[0])),)]
  elif len(f)==2:
   a,b=f;S=[num(one(a)),*[w for k,w in sorted(edge_splits[f].items())],num(one(b))]
   ans=[kt((u,v)) for u,v in zip(S,S[1:])]
  else:
   out=[refine(f[:j]+f[j+1:]) for j in range(len(f))]
   if all(len(a)==1 for a in out):ans=[kt(num(one(v)) for v in f)]
   else:
    c=num(center(f));ans=[kt((c,*t)) for a in out for t in a]
  high[f]=ans;return ans
 J=[]
 for f in M:J.extend(refine(f))
 assert len(J)==len(set(J))
 for a in M:
  for k in range(1,4):
   for f in combinations(a,k):refine(f)
 assert set().union(*(set(refine(f)) for f in bd(M)))==bd(J)
 Q0={t for fs in via_face.values() for t in fs}
 assert Q0<=bd(J)
 return sorted(J),high,len(refined),Q0
def tapered(M,high,N):
 # Triangulate f×I for each old simplex f, bottom unchanged, top refined.
 # On every lateral prism use the same cached triangulation and cone boundary from an interior vertex.
 free=max(v for cells in high.values() for c in cells for v in c)+N+1
 P={}
 def prism(f):
  nonlocal free
  if f in P:return P[f]
  T=[tuple(N+x for x in t) for t in high[f]]
  if len(T)==1:
   S=product([f],[(0,1)],lambda x,t:x if t==0 else N+high[(x,)][0][0])
  else:
   sides=[f,*T]
   for i in range(len(f)):sides+=prism(f[:i]+f[i+1:])
   c=free;free+=1
   S=[kt((c,*t)) for t in sides]
  P[f]=S;return S
 fen=[c for f in M for c in prism(f)]
 return sorted(fen),free
def main(core,fill,out):
 seq=core.pop('facets')
 core.pop('boundary_facets',None)
 ids={v:i for i,v in enumerate(sorted({tuple(x) for f in seq for x in f}))}
 old=sorted(kt(ids[tuple(v)] for v in f) for f in seq);N=len(ids)
 del seq
 C=core['attachments']['C']
 M=sorted(kt(ids[tuple(v)] for v in f) for f in C['horizontal_C'])
 parents=[tuple(ids[tuple(v)] for v in t) for t in fill['core_parent_triangles']]
 assert set(M)<=bd(old) and {kt(t) for t in parents}<=bd(M)
 statC=audit(M,3);assert statC['boundary_components']==4
 J,high,nfine,QT=mesh(M,parents,fill['interface_refinement'])
 # IDs 0..N-1 are the old core, N..N+nfine-1 the refined upper slice.
 tapered_cells,fresh=tapered(M,high,N)
 shared_old=set(bd(old))&set(bd(tapered_cells));assert shared_old==set(M)
 def collar(x,t):return (N if t==0 else fresh)+x
 upper=product(J,[(0,1)],collar)
 top={kt(N+x for x in j) for j in J}
 assert set(bd(tapered_cells))&set(bd(upper))==top
 port=product(sorted(QT),[(0,1)],collar)
 assert set(port)<=bd(upper)
 # Re-staircase the already built solid torus, ordering the attaching
 # vertices by their common overlay IDs, so the two full port lists coincide.
 oldf=[tuple(t) for t in fill['facets']]
 solid=sorted({kt(x//2 for x in t) for t in bd(oldf) if not any(x%2 for x in t)})
 assert len(solid)==fill['summary']['solid_torus']['facets']
 inv={v:int(o) for o,v in fill['overlay_to_solid_torus_vertex'].items()}
 other=sorted({x for t in solid for x in t}-set(inv))
 fids=dict(inv);fids.update({x:len(inv)+i for i,x in enumerate(other)})
 solid=sorted(kt(fids[x] for x in t) for t in solid)
 lo=fresh+nfine; L=len(inv)
 def fill_ids(x,t):return collar(x,t) if x<L else lo+2*(x-L)+t
 fill_re=product(solid,[(0,1)],fill_ids)
 assert set(bd(fill_re))&set(bd(upper))==set(port)
 assert not(set(bd(fill_re))&set(bd(old)))
 assert not(set(bd(fill_re))&set(bd(tapered_cells))-set(port))
 print('blocks',len(old),len(tapered_cells),len(upper),len(fill_re),file=sys.stderr,flush=True)
 allf=sorted(old+tapered_cells+upper+fill_re)
 assert len(allf)==len(set(allf))
 stat=audit(allf,4)
 BB=sorted(bd(allf)); assert len(BB)==stat['boundary_facets']
 disk=[kt(fill_ids(fids[x],0) for x in t) for t in fill['solid_meridian_disk_triangles']]
 walk=[fill_ids(fids[x],0) for x in fill['positive_disk_boundary_walk']]
 dset=set(disk)
 for f in fill_re:
  for t in combinations(f,3):dset.discard(t)
 assert not dset
 assert not(set(port)&set(BB))
 pieces={'unfilled_core_facets':len(old),'first_collar_facets':len(tapered_cells),'second_collar_facets':len(upper),'corner_filling_facets':len(fill_re)}
 # Keep source coordinates / peripheral marked loops as symbolic recipe even if a marked edge was subdivided.
 (out/'core_O_filled.json').write_text(json.dumps({'facets':allf,'boundary_facets':BB,'pre_glue_source_face_data':
 {'C_horizontal_three_manifold':M,'core_torus_parent_faces':parents,'matched_3d_attaching_faces':port,
 'inward_collar_faces':sorted(top),'wide_C_boundary_components':statC['boundary_components']},
 'literal_filling_meridian_disk':disk,'disk_boundary_walk_of_winding_3_1':walk,
 'interior_corner_core_longitude_class':[1,0], 'peripheral_meridian_killed':[3,1],
 'given_basis':['q_meridian','co_moving_C_time'],'tournament_encoding':
 {'bank_A':'pair of two least tagged vertex ids of a pentachoron','bank_B':'triple of three remaining ids',
 'rule':'orient A to B iff ordered-disjoint union is a listed facet; orient all others by bank order and within-bank order'},
 'constructive_summary':pieces,'manifold':stat},separators=(',',':'))+'\n')
 print(json.dumps({'sizes':pieces,'attached_port_tets':len(port),'C_horizontal':statC,'manifold':stat},indent=2))
if __name__=='__main__':
 out=Path(sys.argv[3]);out.mkdir(exist_ok=True);main(view(sys.argv[1]),view(sys.argv[2]),out)
