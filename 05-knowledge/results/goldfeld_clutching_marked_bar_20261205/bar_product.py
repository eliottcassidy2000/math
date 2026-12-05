"""Exact random-access 4D generalized facet list for S^1 × a 3D triangulation."""
import itertools as it,json,random,sys
P=list(it.permutations(range(4)));PID={p:i for i,p in enumerate(P)}
C=((0,1),(0,2),(1,2));PER=24*len(C)*4
class Product:
 def __init__(self,G):self.G=G
 def at(self,i):return i//PER,P[(i%PER)//12],(i%12)//4,i%4
 def num(self,t,p,e,s):return t*PER+PID[p]*12+e*4+s
 def corners(self,e,s):
  a,b=C[e];return [(r,a) for r in range(s+1)]+[(r,b) for r in range(s,4)]
 def face(self,i,j):
  t,p,e,s=self.at(i)
  z=self.corners(e,s);w=z[:j]+z[j+1:];V=set(w);ranks={r for r,_ in w}
  candidates=[]
  if len(ranks)==3:
   r=next(r for r in range(4) if r not in ranks)
   if r<3:
    q=list(p);q[r],q[r+1]=q[r+1],q[r]
    candidates=[(t,tuple(q),e,s)]
   else:
    A=self.G[t][p[3]]
    if not A:return None
    u,h=A;candidates=[(u,tuple(h[x] for x in p),e,s)]
  else:
   levels={l for _,l in w}
   if len(levels)==1:
    l=next(iter(levels));e1=next(v for v,d in enumerate(C) if v!=e and l in d)
    candidates=[(t,p,e1,3 if C[e1][0]==l else 0)]
   else:candidates=[(t,p,e,u) for u in (s-1,s+1) if 0<=u<4]
  out=[]
  for u,q,d,h in candidates:
   dest=self.corners(d,h)
   for k in range(5):
    if V!=set(dest[:k]+dest[k+1:]):continue
    image=[k if j==a else dest.index(v) for a,v in enumerate(z)]
    out.append((self.num(u,q,d,h),image))
  assert len(out)==1,(i,j,out,z,w)
  return out[0]
 def tournament_bit(self,A,B):
  # A/B are (pentachoron, missing corner, retained corner), distinct marked banks.
  a,j,v=A;b,k,w=B
  assert j!=v and k!=w
  f=self.face(a,j)
  return int(f is not None and f[0]==b and f[1][j]==k and f[1][v]==w)
 def validate(self,ids):
  for t in ids:
   for j in range(5):
    f=self.face(t,j)
    if f:
     u,p=f;q=[p.index(v) for v in range(5)]
     assert self.face(u,p[j])==(t,q)
     assert sum(self.tournament_bit((t,j,v),(u,p[j],p[w])) for v in range(5) if v!=j for w in range(5) if w!=j)==4
 def realize(self):
  for i in range(len(self.G)*PER):yield [self.face(i,j) for j in range(5)]
def simplex_boundary4():
 faces=[tuple(x for x in range(5) if x!=i) for i in range(5)];G=[]
 for i,F in enumerate(faces):
  row=[]
  for v in F:
   J=faces[v];row.append((v,[J.index(i if x==v else x) for x in F]))
  G.append(row)
 return G
def main(doc):
 B=Product(simplex_boundary4());X=list(B.realize())
 B.validate(range(len(X)))
 try:
  import regina
  R=regina.Triangulation4();R.newPentachora(len(X))
  for t,row in enumerate(X):
   for j,(k,p) in enumerate(row):
    if R.pentachoron(t).adjacentSimplex(j) is None:
     R.pentachoron(t).join(j,R.pentachoron(k),regina.Perm5(*p))
  assert R.isValid() and R.isOrientable() and R.isClosed()
 except ImportError:pass
 A=Product(doc['pairings']);n=len(A.G)*PER;count3=sum(z is None for row in A.G for z in row)
 ids=random.Random(11).sample(range(n),2500)
 A.validate(ids)
 # Check representative charts for each circle edge and barycentric ordering.
 A.validate(range(PER));A.validate(range(n-PER,n))
 result={'type':"S^1×H(K(11)), source-relative generalized 4D triangulation; not a closed sphere",
     'input_tetrahedra':len(A.G),'pentachora':n,'boundary_tetrahedra':54*count3,
     'random_access_pairing_reciprocity_samples':len(ids)+2*PER,'control_pentachora':len(X)}
 print(json.dumps(result,indent=2))
if __name__=='__main__':
 main(json.load(open(sys.argv[1])))
