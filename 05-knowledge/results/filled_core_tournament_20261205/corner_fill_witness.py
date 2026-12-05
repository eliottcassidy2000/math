"""Refine an actual solid torus to match the marked core corner; product with I."""
from collections import defaultdict
from itertools import combinations
from fractions import Fraction as Q
import json,pathlib,sys
from caps import product,cycle
from marked_bars_45_67 import audit,bd
from cusp_splice_overlay import make
def kt(xs):return tuple(sorted(xs))
E1=[['1','0','0'],['0','1','0'],['0','0','1']]
def rec(i,lift):
 return {'tet':i,'ideal_vertex':0,'lift':[[str(x) for x in p] for p in lift],'barycentric':E1}
def doc(name,F):
 return {'source':name,'charts':[{'normalized_periods':[[1,0],[0,1]],'lifted_triangles':F}]}
def makefill(core):
 C=core['attachments']['C']['corner_torus']
 target=[rec(i, [[Q(x,n) for x,n in zip(z,C['target_periods'])] for z in uv]) for i,(t,uv) in enumerate(C['chart_lifts'])]
 M=[[3,1],[1,0]]
 # Solid torus: triangle-fan disk times a circle, chart coordinates meridian then longitude.
 disks=sorted(kt((3,*e)) for e in cycle(3));a=lambda y,x:4*y+x
 G=product(cycle(3),disks,a)
 T=sorted(bd(G));assert len(T)==18
 def lay(f):
  p=[(x%4,x//4) for x in f];assert all(x<3 for x,y in p)
  z=[{u[i] for u in p}=={0,2} for i in range(2)]
  return [[Q(3 if z[i] and u[i]==0 else u[i],3) for i in range(2)] for u in p]
 source=[rec(i,lay(t)) for i,t in enumerate(T)]
 O=make(doc('disk boundary × longitude',source),doc('actual core corner 0|7 at q',target),0,0,A=M)
 edge_split=defaultdict(dict); pieces=defaultdict(list); overlay_ids={}
 def point(t,b):
  return tuple((v,Q(x)) for v,x in zip(t,b) if Q(x))
 for f in O['triangles']:
  i=f['source_ideal_corner'][0]
  t=T[i]; z=tuple(point(t,u) for u in f['source_barycentric'])
  pieces[t].append(z)
  for p,k in zip(z,f['vertices']):
   if p in overlay_ids:assert overlay_ids[p]==k
   overlay_ids[p]=k
   if len(p)==2:
    e=tuple(v for v,w in p);edge_split[e][p[1][1]]=p
 assert len(set(overlay_ids.values()))==len(overlay_ids)
 def vertex(i):return ((i,Q(1)),)
 def center(f):return tuple((i,Q(1,len(f))) for i in f)
 sides={}
 def side(f):
  if f in pieces:return pieces[f]
  if f in sides:return sides[f]
  out=[];c=center(f)
  for i,j in [(0,1),(1,2),(2,0)]:
   a,b=f[i],f[j]; e=kt((a,b)); z=[edge_split[e][y] for y in sorted(edge_split[e])]
   if a>b:z.reverse()
   p=[vertex(a),*z,vertex(b)]
   out += [(c,u,v) for u,v in zip(p,p[1:])]
  sides[f]=out;return out
 V={}
 def num(p):return V.setdefault(p,len(V))
 J=[]
 for t in G:
  c=num(center(t))
  for i in range(4):
   for f in side(t[:i]+t[i+1:]):J.append(kt((c,*map(num,f))))
 B=bd(J)
 assert B=={kt(num(p) for p in f) for fs in pieces.values() for f in fs}
 assert len(B)==len(O['triangles'])
 coord={k:num(p) for p,k in overlay_ids.items()}
 assert {kt(coord[i] for i in t['vertices']) for t in O['triangles']}==B
 assert len(set(J))==len(J)
 H=product(sorted(J),[(0,1)],lambda a,b:2*a+b)
 disk=sorted(kt(num(p) for p in f) for t in disks for f in side(kt(a(0,x) for x in t)))
 from collections import Counter
 edge_mult=Counter(e for t in disk for e in combinations(t,2))
 assert set(edge_mult.values())=={1,2}
 ring=defaultdict(set)
 for (a0,b0),n in edge_mult.items():
  if n==1:ring[a0].add(b0);ring[b0].add(a0)
 assert all(len(adj)==2 for adj in ring.values())
 edge_shift={}
 for t in O['triangles']:
  base_ids=[coord[v] for v in t['vertices']];uv=[tuple(map(Q,x)) for x in t['target_lift']]
  for i in range(3):
   j=(i+1)%3;d=tuple(b-a for a,b in zip(uv[i],uv[j]))
   for pair,v in (((base_ids[i],base_ids[j]),d),((base_ids[j],base_ids[i]),tuple(-a for a in d))):
    if pair in edge_shift:assert edge_shift[pair]==v
    edge_shift[pair]=v
 walk=[min(ring)];prev=None
 while True:
  nxt=min(ring[walk[-1]]-{prev})
  if nxt==walk[0]:break
  prev=walk[-1];walk.append(nxt)
 assert len(walk)==len(ring)
 sh=[edge_shift[a,b] for a,b in zip(walk,walk[1:]+walk[:1])]
 wind=tuple(map(sum,zip(*sh)));assert wind in ((3,1),(-3,-1))
 if wind==(-3,-1):walk.reverse()
 Hb=bd(H); port=product(sorted(B),[(0,1)],lambda a,b:2*a+b)
 assert set(port)<=Hb
 rep={'solid_torus':audit(J,3),'corner_fill':audit(H,4),'corner_overlay':O['f_vector'],'attaching_tetrahedra':len(port)}
 print(json.dumps(rep,indent=2))
 return {'summary':rep,'facets':H,'attaching_tetrahedra':port,
  'interface_refinement':O,'overlay_to_solid_torus_vertex':coord, 'solid_meridian_disk_triangles':disk,'positive_disk_boundary_walk':walk,
  'core_parent_triangles':[t for t,uv in C['chart_lifts']],
  'status':'Filling block and marked corner torus common refinement only. The core 3D collar has not been refined/identified.'}
if __name__=='__main__':
 P=pathlib.Path(sys.argv[1]);d=makefill(json.loads(P.read_text()));(P.parent/'corner_fill.json').write_text(json.dumps(d,separators=(',',':'))+'\n')
