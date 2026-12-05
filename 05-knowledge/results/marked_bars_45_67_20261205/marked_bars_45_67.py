"""Exact facets for the two non-knot bars in X-geometry.tex, Tables 1–2."""
from collections import defaultdict, Counter, deque
from itertools import combinations
import json, pathlib, sys
import regina
from caps import cycle, product, oriented_manifold_boundary
OUT=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'bars45_67')
OUT.mkdir(exist_ok=True)
def sortedt(t):return tuple(sorted(t))
def bd(F):
 C=Counter(f[:j]+f[j+1:] for f in F for j in range(len(f)))
 assert set(C.values())<={1,2}
 return {f for f,k in C.items() if k==1}
def audit(F,d):
 R=regina.Triangulation3() if d==3 else regina.Triangulation4()
 ad=R.newTetrahedra if d==3 else R.newPentachora
 get=R.tetrahedron if d==3 else R.pentachoron
 perm=regina.Perm4 if d==3 else regina.Perm5
 ad(len(F));reg={}
 for i,s in enumerate(F):
  for j in range(d+1):
   f=s[:j]+s[j+1:]
   if f not in reg:reg[f]=(i,j);continue
   k,l=reg.pop(f);t=F[k]
   assert get(i).adjacentSimplex(j) is None and get(k).adjacentSimplex(l) is None
   get(i).join(j,get(k),perm(*[l if a==j else t.index(v) for a,v in enumerate(s)]))
 assert R.isValid() and R.isOrientable() and R.isConnected()
 if d==3: assert not R.isIdeal()
 assert (len(reg)>0)==(not R.isClosed())
 return {'facets':len(F),'boundary_facets':len(reg),'boundary_components':R.countBoundaryComponents()}
def dump(name,o):
 (OUT/name).write_text(json.dumps(o,separators=(',',':'))+'\n')
def square(i,j):return [(i,j),(i+1,j),(i+1,j+1),(i,j+1)]
def tris(S):return [tuple(S[i] for i in t) for t in [(0,1,2),(0,2,3)]]
def shear(P,h,leg_of_edge):
 reference={k:(sum(h.values()) if k==min(h) else 0) for k in h}
 desired=dict(h);h={k:h[k]-reference[k] for k in h}
 # Oriented triangles in P. A dual path from leg A to B carries one coboundary-free flow.
 D=defaultdict(list); raw={}
 for i,t in enumerate(P):
  for a,b in zip(t,t[1:]+t[:1]):
   e=sortedt((a,b));D[e].append((i,1 if (a,b)==e else -1))
 legs=defaultdict(list);adj=defaultdict(list)
 for e,ds in D.items():
  if len(ds)==1:
   legs[leg_of_edge(e)].append((e,*ds[0]))
  else:
   (i,s),(j,t)=ds;assert s==-t
   adj[i].append((j,e,s));adj[j].append((i,e,t))
 assert set(legs)==set(h)
 root=sorted(h)[0]; z=Counter()
 for k in sorted(h):
  if k==root or h[k]==0:continue
  u,i,s=legs[root][0];v,j,t=legs[k][0]
  previous={i:None};travel=[i]
  for a in travel:
   for b,e,es in adj[a]:
    if b not in previous:previous[b]=(a,e,es);travel.append(b)
  assert j in previous
  z[u]+=s*h[k];z[v]-=t*h[k]
  while j!=i:
   j,e,es=previous[j];z[e]-=es*h[k]
 for e,ds in D.items():
  for i,s in ds:raw[i]=raw.get(i,0)+s*z[e]
 assert all(v==0 for v in raw.values())
 # Positive leg conventions are opposite to oriented pants boundary.
 assert {k:sum(-s*z[e] for e,i,s in vals) for k,vals in legs.items()}==h, ({k:sum(-s*z[e] for e,i,s in vals) for k,vals in legs.items()},h)
 return {'edge_turns':[[*e,v] for e,v in sorted(z.items()) if v],
         'positive_leg_edges':{k:[[e[0],e[1],-s] for e,i,s in x] for k,x in legs.items()},
         'leg_turns':h,'reference_leg_twists':reference,'final_leg_twists':desired}
def product45():
 n=6;ix=lambda t:(t[0]%n)*n+t[1]%n
 T=[];S={4:[],5:[]};L={4:[],5:[]}
 for i in range(n):
  for j in range(n):
   if (i,j)==(3,3):continue
   for t in tris(square(i,j)):
    a=tuple(map(ix,t));T.append(sortedt(a))
    (S if i==0 else L)[4].append(a)
    (S if j==0 else L)[5].append(a)
 u=lambda x,t:2*x+t
 H=product(sorted(T),[(0,1)],u)
 wall=product([sortedt(tuple(map(ix,(a,b)))) for a,b in zip(square(3,3),square(3,3)[1:]+square(3,3)[:1])],[(0,1)],u)
 boundary={'pants4':[sortedt(u(x,0) for x in t) for t in L[4]],
  'pants5':[sortedt(u(x,1) for x in t) for t in L[5]],
  'self4':[sortedt(u(x,0) for x in t) for t in S[4]],
  'self5':[sortedt(u(x,1) for x in t) for t in S[5]],'external':wall}
 assert len(set().union(*map(set,boundary.values())))==sum(map(len,boundary.values()))
 assert set().union(*map(set,boundary.values()))==bd(H)
 V=lambda f,a:2*n*n*f+a
 F=product(cycle(3),H,V)
 BF={k:product(cycle(3),sorted(v),V) for k,v in boundary.items()}
 assert bd(F)==set().union(*map(set,BF.values()))
 def leg4(e):
  x={a//n for a in e}
  return 1 if x=={0} else 6 if x=={1} else 2
 def leg5(e):
  y={a%n for a in e}
  return 0 if y=={0} else 7 if y=={1} else 2
 h4={1:1,6:0,2:1};h5={0:2,7:0,2:-1}
 assert sum(h4.values())==2 and sum(h5.values())==1
 assert (h4[1]+h4[6],h5[0]+h5[7],h4[2]+h5[2])==(1,2,0)
 rep={'three_dimensional_slice':audit(H,3),'four_dimensional_bar':audit(F,4),'boundary_parts':{k:len(v) for k,v in BF.items()}}
 dump('bar45.json',{'facets':F,'boundary_facets_by_region':BF,
  'shears':{'4':shear(L[4],h4,leg4),'5':shear(L[5],h5,leg5)},'summary':rep,
  'circle_orientation':{'4':1,'5':-1},
  'marked_attaching_loops':{'self4':'grid circle x=0.5','self5':'grid circle y=0.5','crossing':'(0.5,0.5) in oriented surface coordinates'},
  'slope_maps':{'4:1>4:6':[[1,1],[0,-1]],'5:0>5:7':[[1,2],[0,-1]],'4:2>5:2':[[-1,0],[0,1]]}})
 return rep
def cable67():
 # Disk with two square holes; R is the exact half-turn (indices are unscaled).
 surface=[t for i in range(6) for j in range(4) if (i,j) not in [(1,1),(4,2)] for t in tris(square(i,j))]
 surface={sortedt(t) for t in surface}
 rho=lambda x:(6-x[0],4-x[1])
 assert {sortedt(map(rho,t)) for t in surface}==surface
 # Triangular prism fans on the double cover. Support vertices are tuples of actual
 # base points (x,y,k); centers on a rectangle/prism are tagged by their full support.
 def base(a,k):return (*a,k%6)
 def turn(v):x,y,k=v;return 6-x,4-y,(k+3)%6
 def time(v):x,y,k=v;return x,y,(-k)%6
 def tag(xs):return sortedt(xs)
 def canonical(xs):return min(tag(xs),tag(map(turn,xs)))
 def rvertex(xs):return canonical(list(map(time,xs)))
 T=[]
 for k in range(6):
  for t in sorted(surface):
   B=[base(x,k) for x in t];U=[base(x,k+1) for x in t];C=canonical(B+U)
   wrap=[[canonical([x]) for x in z] for z in (B,U)]
   for a,b in [(0,1),(1,2),(2,0)]:
    q=[B[a],B[b],U[b],U[a]];m=canonical(q)
    for x,y in zip(q,q[1:]+q[:1]):wrap.append([m,canonical([x]),canonical([y])])
   for q in wrap:T.append(sortedt((C,*q)))
 # Verify covering degree exactly two; the vertex rule along stars is free.
 assert set(Counter(T).values())=={2}
 T=sorted(set(T));vertices=sorted({v for f in T for v in f});lookup={v:i for i,v in enumerate(vertices)}
 M=[sortedt(lookup[x] for x in t) for t in T]
 R=[lookup[rvertex(v)] for v in vertices]
 assert all(R[R[j]]==j for j in range(len(R)))
 assert {sortedt(R[i] for i in t) for t in M}==set(M)
 bound=bd(M);parts=defaultdict(set)
 for t in bound:
  vv={z for v in t for z in vertices[v]}
  outer=all(x in (0,6) or y in (0,4) for x,y,k in vv)
  parts['outer' if outer else 'inner'].add(t)
 assert len(parts)==2 and all({sortedt(R[i] for i in t) for t in ba}==ba for ba in parts.values())
 p=lambda x,t:2*x+t
 F=product(M,[(0,1)],p)
 end0={sortedt(p(x,0) for x in t) for t in M};end1={sortedt(p(x,1) for x in t) for t in M}
 strips={key:product(sorted(val),[(0,1)],p) for key,val in parts.items()}
 assert bd(F)==end0|end1|set().union(*map(set,strips.values()))
 # At each seam, ordered slope basis is (regular fiber, positive section).
 # R sends fiber f to -f; target positive section is R l + f.
 A=((-1,-1),(0,1))
 assert tuple(sum(row[i]*v for i,v in enumerate((-1,2))) for row in A)==(-1,2)
 rep={'seam':audit(M,3),'bar':audit(F,4),'strip_tetrahedra':{k:len(v) for k,v in strips.items()},
      'exceptional_core_edges':3,'paired_end_tetrahedra':len(M)}
 assert rep['seam']['boundary_components']==2 and rep['bar']['boundary_components']==1
 # Exceptional orbit and a regular orbit as actual time polygons.
 def orbit(x,N):return [lookup[canonical([base(x,k)])] for k in range(N)]
 exceptional=orbit((3,2),3);regular=orbit((0,0),6)
 edges={e for t in M for e in combinations(t,2)}
 assert all(len(set(q))==len(q) and all(sortedt((a,b)) in edges for a,b in zip(q,q[1:]+q[:1])) for q in [exceptional,regular])
 def loops():
  outer_xy=[(i,0) for i in range(7)]+[(6,j) for j in range(1,5)]
  outer_path=[(x,0) for x in outer_xy]+[((6,4),k) for k in (1,2)]
  inner_x=[(1,1),(1,2),(2,2),(2,1)]
  out=[[lookup[canonical([base(x,k)])] for x,k in outer_path],
       [lookup[canonical([base(x,0)])] for x in inner_x]]
  for q in out:
   assert len(set(q))==len(q)
   assert all(sortedt((a,b)) in edges for a,b in zip(q,q[1:]+q[:1]))
  return {name:{'seam6_section':q,'seam7_section_concatenate':[[R[i] for i in q],orbit(x,6)],
    'positive_regular_fiber':orbit(x,6)} for name,q,x in zip(('outer','inner'),out,((0,0),(1,1)))}
 dump('bar67.json',{'seam_facets':M,'seam_vertex_support':vertices,'facets':F,'match_strips':strips,
   'end0_facets':sorted(end0),'end1_facets':sorted(end1),'end_time_reflection':R,
   'exceptional_core':exceptional,'regular_orbit':regular,
   'seam6_legs':{'outer':4,'inner':0,'exceptional':10},
   'seam7_legs':{'outer':1,'inner':5,'exceptional':11},
   'boundary_port_edge_walks':loops(), 'source_section_time_turns':{'outer':1,'inner':0,'exceptional':1},
   'target_section_time_turns':{'outer':1,'inner':2,'exceptional':1},
   'slope_map_each_leg':A,'meridian_both_marked_charts':[-1,2],'summary':rep})
 return rep
if __name__=='__main__':
 print(json.dumps({'45':product45(),'67':cable67()},indent=2))
