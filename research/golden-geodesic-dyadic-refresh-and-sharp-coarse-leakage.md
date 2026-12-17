# Dyadic recursion on the Golden Geodesic: local refresh and exact coarse leakage

Griff Gurwell's *The Golden Geodesic as a Spherical Computer*, second revision, §§2,6,7 (attached December 11 preprint), uses the antipodal quotient of an icosahedral frequency mesh and separates the global projective bit from contractible face cycles. The [public Golden Geodesic project](https://ctftheory.com/golden-geodesic-144000-fibonacci-grid/) gives the geometric starting point; the construction here is a new **dyadic** experiment in its mathematical graph model, not the manuscript's frequency-120 experiment, historical interpretation, or physical-device claims. It also builds on [the archive's refinement/carrier distinction](https://github.com/eliottcassidy2000/math/blob/805e23d8760ae0f9e916b9b79b941ae34102bf4b/05-knowledge/results/subdivision_carriers_and_anchor_coverage_20261004.md).

## A coherent marked recursion, with no extra global bit

Let Q_f be the antipodal quotient of the class-I icosahedral mesh, and let Z_f and B_f be its binary edge circulations and its face boundaries. On an integer refinement Q_f→Q_(rf), map each edge to the sum of its r subdivided edges, and each oriented face (over F₂) to the sum of its r² children. These maps commute with boundary. In each parent face, omit **one marked child** and let U_a be the span of the other child face boundaries. Write J for the edge subdivision map. Then the exact split is

```
B_(rf) = J B_f ⊕ ⊕_a U_a,
Z_(rf) = J Z_f ⊕ ⊕_a U_a.
```

The only dependence among all fine face boundaries is the all-face sum, since the dual graph is connected. In a face-chain representative, a coarse face contributes the same coefficient to all its children; subtract that coefficient (read at the marked child), leaving coefficients supported on the unmarked children. If the lifted coarse contribution equals a sum of unmarked boundaries, equality of the underlying face chains is modulo the all-face sum; testing every marked child makes the coarse coefficients either all zero or all one, both giving zero coarse boundary. This proves the first split. The edge lift preserves the orientation character by subdividing each lifted path in the same spherical cover, so it preserves the one quotient dimension and proves the second split.

If the mark is followed down through successive children, two-stage complements equal the direct complement with the terminal descendant marked. In each original face the direct complement consists exactly of coefficients zero at that terminal face; both the lifted intermediate complement and the next local complement satisfy this, and their dimensions add to the direct dimension. This is coherent recursion on **named charts**, not just visually similar geometry. Fresh independent fair coins on the unmarked face boundaries need exactly (r²−1)·10f² independent bits at a step to randomize the newly added part uniformly. If the coarse boundary component is also independently uniform, the whole result is uniform in its logical class. If the coarse state is held fixed, local refresh alone is a different experiment.

For four-way refinement use the unique central child of each triangle. The choice commutes with the rotations and antipodal map, and the terminal marked face always has its centroid at the original centroid. Starting from Q₁ and taking k steps, frequency f=2^k, the independent **new** random bits total 10(f²−1), and all fine states in the selected affine slice can be generated in any nested grouping of the steps.

## Exact minimum to learn anything about the fixed coarse state

Assume the ten marked terminal faces are the recursively central ones. Hold an arbitrary coarse circulation c in Z₁ fixed, and set the fine word to Jc+u with u uniform in the fine-only complement U. A read is one individual fine edge value. Then the smallest budget for obtaining **any nonconstant function of the coarse circulation**, even adaptively, is exactly

```
2 floor(2f/3) + 1,   f=2^k.
```

In particular the small thresholds are 1,3,5,11,21,43 at frequencies 1,2,4,8,16,32. The output of the matching measurement is an individual coarse seam bit, not necessarily the global logical bit; the latter has a different distance model.

**Linear reduction.** A fine parity mask annihilates U iff it has even dual degree at every fine face except the ten marked ones. Thus it is a union (over F₂) of closed dual trails and dual paths with marked endpoints. Below the least support of such a mask nonzero on JZ₁, the distribution of all read coordinates is independent of c: the image of U under the read map is a linear subspace, and every shift from JZ₁ lies in that same subspace, since every parity vanishing on the image of U also vanishes on the shifts. This argument applies to the coordinates queried on every adaptive transcript; their response probabilities are therefore independent of c.

**Distance to an exit.** In a parent triangle use integral barycentric labels. An upward child with base (i,j,l), sum f−1, has corners base+e_s; a downward child with base sum f−2 has corners base+e_s+e_t. In the dual, an up-to-down step subtracts one from one base coordinate; a down-to-up step adds one to one coordinate. A child incident to a chosen seam is up, with the corresponding base coordinate zero. Starting at an upward face with that coordinate a takes at least 2a dual steps to reach the seam (each decrease needs an up/down pair); starting down takes 2a+1. Both are attainable by returning through a different coordinate at each step. At the centered terminal face the base coordinates are equal: (f−1)/3 in the up case and (f−2)/3 in the down case. Thus its minimum dual distance to *each* seam is floor(2f/3). Paths between distinct anchors require two such approaches and at least one seam crossing. Adjacent parents attain the bound: mirror the approach across their seam to use the same fine edge. Reading the parity along that path observes exactly the selected coarse seam bit, since crossings of other fine edges do not touch the lift of the coarse edge skeleton.

**A closed trail cannot leak sooner.** A dual closed trail trivial in projective homology pairs to zero with all primal circulations. A nontrivial one lifts from a point on the sphere to its antipode. Realize a dual step through the shared edge midpoint on the original piecewise-flat icosahedron, with parent edge length E. Its length is E/(sqrt(3)f). The radial map to the unit sphere expands these piecewise lengths by at most 1/r_i, where r_i is the inradius: its differential at x has norm 1/|x|. The regular icosahedron has r_i/E=sqrt(3)(3+sqrt(5))/12>1/2, obtained directly from its golden coordinates. The lifted spherical distance is at least pi, so the trail has length in edges greater than (pi sqrt(3)/2) f, which exceeds 2 floor(2f/3)+1 for f≥1. A leaking dual mask therefore needs at least the anchor-path bound, and the mirrored path attains it.

This is one precise answer to what to keep under recursive copying: the child face itself need not be globally secret, but the **omitted marked face** and the **coarse seam read it enables** must remain associated. Forgetting the marks can preserve the dimension and logical bit while losing the exact observation model. In particular, full private refresh and fresh-scale-only refresh are not interchangeable.

## Replay

This builds the combinatorial meshes and checks distances between all distinct parent anchors (including every shared-seam pair on the cover), plus the cycle dimension. The graph uses only the regular icosahedron adjacency and integer face labels.

```python
from itertools import product,combinations
from collections import deque,Counter
import sys
phi=(1+5**.5)/2
V=[v for s,t in product([-1,1],repeat=2) for v in [(0,s,t*phi),(s,t*phi,0),(t*phi,0,s)]]
anti=[V.index(tuple(-v for v in u)) for u in V]
E={e for e in combinations(range(len(V)),2) if abs(sum((V[e[0]][j]-V[e[1]][j])**2 for j in range(3))-4)<1e-6}
F=[a for a in combinations(range(len(V)),3) if all(e in E for e in combinations(a,2))]
def k(face,ix):return tuple(sorted((v,c) for v,c in zip(face,ix) if c))
def cell(f):
 P={}; I={}; E={}
 def push(face,cs):
  a=tuple(sorted(P[k(face,c)] for c in cs));I[a]=len(I)
  for e in combinations(a,2):E.setdefault(e,[]).append(I[a])
 for face in F:
  for i in range(f+1):
   for j in range(f+1-i):
    p=k(face,(i,j,f-i-j));P.setdefault(p,len(P))
  for i in range(f):
   for j in range(f-i):
    t=f-i-j
    push(face,((i+1,j,t-1),(i,j+1,t-1),(i,j,t)))
    if t>=2:push(face,((i+1,j,t-1),(i,j+1,t-1),(i+1,j+1,t-2)))
 A=[set() for _ in P]; B=[set() for _ in I]
 for (u,v),(j,k0) in E.items():
  A[u].add(v);A[v].add(u);B[j].add(k0);B[k0].add(j)
 antiA=[P[tuple(sorted((anti[v],c) for v,c in p))] for p in P]
 antiB=[I[tuple(sorted(antiA[x] for x in t))] for t in I]

 anchor=[]
 for face in F:
  c=f//3
  co=[list(a) for a in product([0,1],repeat=3) if sum(a)==f%3]
  key=tuple(sorted(P[k(face,tuple(c+y for y in a))] for a in co))
  anchor.append(I[key])
 distances=[bfs(B,x) for x in anchor]
 from fractions import Fraction
 expected=2*(2*f//3)+1
 assert min(a[y] for i,a in enumerate(distances) for j,y in enumerate(anchor) if i!=j)==expected
 assert all(a[anchor[j]]==expected for i,a in enumerate(distances) for j in range(i+1,len(F)) if len(set(F[i])&set(F[j]))==2)
 # Every edge is included in at most two children; the sole boundary equation
 # is the all-face sum. Dimensions use the antipodal quotient.
 qE=len(E)//2;qV=len(P)//2;qF=len(I)//2
 assert qE-qV+1==qF==10*f*f
 return expected,qF-10
def bfs(G,u):
 D=[-1]*len(G);D[u]=0;Q=deque([u])
 while Q:
  a=Q.popleft()
  for b in G[a]:
   if D[b]==-1:D[b]=D[a]+1;Q.append(b)
 return D

for f in [1,2,4,8,16,32]:
 print(f,*cell(f))

```
