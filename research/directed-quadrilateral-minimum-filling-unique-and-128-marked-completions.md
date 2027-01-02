# A directed quadrilateral has a unique minimum cyclic-triangle filling up to relabeling

The object is a simple directed circuit $0\to1\to2\to3\to0$ and an unordered family of directed triangular faces in a tournament, whose unoriented edge XOR is the circuit. Extra sites are allowed. See [directed versus undirected fillings](https://github.com/eliottcassidy2000/each-problem/commit/dd9fc771d0d11609797a8c84976ad8c28611febe) for the polygon obstruction.

**Computer-assisted classification.** The minimum is 12 faces. Every minimum uses exactly eight sites, with **one** face pattern up to rotation of the directed boundary and permutation of the four extra sites (no reflection required):

```
014 035 045 125 146 157 167 234 245 346 357 367
```

Triples specify supports. The boundary orients the faces uniquely by propagation along shared edges. There are 48 labeled fillings on the fixed eight sites and **128** isomorphism classes of marked eight-site tournament completions. This does not assert uniqueness of the full tournament.

## Why seven sites suffice for all smaller budgets

Take an inclusion-minimal filling with $f$ faces. Leave one copy of each boundary edge unpaired; glue the other occurrences in pairs by their labels. Separate each vertex into the components of its link. This gives a compact triangulated surface, allowing parallel edges: each link component is a circle or interval. At each boundary label exactly two link endpoints occur, so one interval carries both of its boundary contacts. The boundary stays one circle. Any other component would have zero XOR and could be removed, so the surface is connected.

The edge cochain giving 1 on each directed arc with coefficients modulo three sums to zero on every face but evaluates to 4 on the directed boundary. An orientable surface would sum coherently oriented faces to yield that boundary or its negative, impossible. Thus $\chi\le0$. The edge count is $(3f+4)/2$, so the number of original labels used is at most the normalized vertex count
$$ V'=\chi+(f+4)/2\le(f+4)/2.$$
The budget is even by parity. Ten faces or fewer therefore use at most seven labels. For 12 faces the bound is eight. Equality forces a Möbius band, and the displayed pattern has exactly four single and sixteen double edges, so it needs no parallel edges or split sites.

Here is a separate **non-branching lower certificate**. Pad to seven sites. For every assignment of the 17 free arcs, the boundary lies outside even the *linear span* over $\mathbb F_2$ of the cyclic triangles, with no face-count restriction.

```python
from itertools import combinations
def bit(i,j):return 1<<edges.index((i,j))
edges=list(combinations(range(7),2))
target=bit(0,1)|bit(1,2)|bit(2,3)|bit(0,3)
fixed=target^bit(0,3)
free=[1<<i for i in range(21) if not (1<<i)&target]
triples=[(bit(i,j),bit(j,k),bit(i,k)) for i,j,k in combinations(range(7),3)]
for m in range(1<<17):
 z=fixed+sum(bit for i,bit in enumerate(free) if m>>i&1)
 piv={}
 def reduce(e):
  while e and e.bit_length() in piv:e^=piv[e.bit_length()]
  return e
 for a,b,c in triples:
  if bool(z&a)==bool(z&b)!=bool(z&c):
   w=reduce(a|b|c)
   if w:piv[w.bit_length()]=w
 assert reduce(target)
print('excluded',1<<17)
```

## Counting all minimizers

At any partial selection choose the least mismatched edge. Any completion contains a remaining face there, whose third site is either already seen or can be named with the next label. Its orientation is forced. The mismatch count can fall by at most three per new face. A minimum cannot be reached after an earlier exact XOR, so the following search is exhaustive. The two outputs under first-appearance naming are one orbit after allowing rotations.

```python
from itertools import permutations
def edge(u,v):return (min(u,v),max(u,v))
B={(0,1),(1,2),(2,3),(0,3)}
base={(0,1):0,(1,2):1,(2,3):2,(0,3):3}
out=set()
def rec(F,R,D,n):
 if not R:
  out.add(tuple(sorted(F)));return
 if len(R)>3*(12-len(F)):return
 e=min(R);i=D[e];j=sum(e)-i
 for k in range(min(n+1,8)):
  if k==i or k==j:continue
  t=tuple(sorted((i,j,k)))
  if t in F:continue
  a,b=edge(j,k),edge(k,i)
  if D.get(a,j)!=j or D.get(b,k)!=k:continue
  rec(F+[t],R^{a,b,e},{**D,a:j,b:k},max(n,k+1))
rec([],B,base,4)
print(len(out),{(len(F),len(set(sum(F,())))) for F in out})
def canon(F):
 return min(tuple(sorted(tuple(sorted(p[v] for v in t)) for t in F)) for i in range(4) for s in [1] for z in permutations(range(4,8)) for p in [tuple((i+s*j)%4 for j in range(4))+z])
for F in sorted(set(map(canon,out))):print(' '.join(''.join(map(str,t)) for t in F))
F=canon(next(iter(out)))
stab=[]
for i in range(4):
 for z in permutations(range(4,8)):
  p=tuple((i+j)%4 for j in range(4))+z
  if tuple(sorted(tuple(sorted(p[v] for v in t)) for t in F))==F:stab.append(p)
print(stab)

```

Output: two representatives, both $(12,8)$; one canonical list as above. Its stabilizer consists of the identity and the boundary half-turn fixing all four interior labels. Thus there are $4\cdot4!/2=48$ labeled patterns. Of 28 possible edges 20 are specified, leaving $2^8$ completions of each pattern. The half-turn reverses the unordered diagonal 02, so no completion is fixed by it. This gives $2^8/2=128$ classes with the directed boundary and filling distinguished.
