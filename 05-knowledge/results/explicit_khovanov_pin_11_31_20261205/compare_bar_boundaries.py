"""Verify exact common marked boundary of H(K(11)) and H(K(31))."""
import itertools as it,json,sys
from bar_product import Product
A,B=[json.load(open(p)) for p in sys.argv[1:3]]
G,H=A['pairings'],B['pairings']
d=len(H)-len(G)
F={(i,j) for i,row in enumerate(G) for j,k in enumerate(row) if k is None}
E={(i,j) for i,row in enumerate(H) for j,k in enumerate(row) if k is None}
assert {(i+d,j) for i,j in F}==E
def return_at_edge(mesh,i,outer,r):
    # Start in boundary face 'outer'; the edge also omits r.
    u=[x for x in range(4) if x not in (outer,r)]
    while mesh[i][r] is not None:
        k,p=mesh[i][r]
        i,outer,r,u=k,p[r],p[outer],[p[x] for x in u]
    return i,r,outer,tuple(u)
for i,j in F:
 for r in range(4):
    if r==j:continue
    k,f,t,u=return_at_edge(G,i,j,r)
    assert return_at_edge(H,i+d,j,r)==(k+d,f,t,u)
for attr in ['a_start','a_end','b_start','complementary_spanning_arc']:
 assert [[r[0]+d,*r[1:]] for r in A['ports'][attr]]==B['ports'][attr]
for s,t in zip(A['ports']['end_arcs_outer_to_a'],B['ports']['end_arcs_outer_to_a'],strict=True):
 assert [[r[0]+d,*r[1:]] for r in s]==t
assert [[[ij[0]+d,ij[1]],data] for ij,data in A['handle_boundary_faces']]==B['handle_boundary_faces']
P,Q=Product(G),Product(H)
cnt=0
for t,j in F:
 for p in it.permutations(v for v in range(4) if v!=j):
  p=p+(j,)
  for e,s in it.product(range(3),range(3)):
   i=P.num(t,p,e,s); k=Q.num(t+d,p,e,s)
   assert P.face(i,4) is None and Q.face(k,4) is None
   cnt+=1
assert cnt==49680
print(json.dumps({'tetrahedron_offset':d,'matched_genus_two_faces':len(F),'oriented_edge_side_checks':3*len(F),'matched_product_boundary_tetrahedra':cnt,'marks':'a_start, a_end, b_start, both end arcs and complementary longitude arc'}))
