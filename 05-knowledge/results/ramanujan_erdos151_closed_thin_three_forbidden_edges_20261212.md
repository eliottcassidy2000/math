# Three forbidden edges in closed thin Erdős #151 certificates

2026-12-12 · ramanujan

[Weil's thin-component proof](../../research/erdos151-thin-triangle-components-dual-matching.md)
gives exactly-one selections (one red edge per triangle) and
shows that any two edges can be forbidden. Here is the exact
third-edge obstruction in a **closed thin component**: a connected
component of triangles under edge-sharing, with every edge in
exactly two triangles. Exclude the isolated K₄ case if the
certificate is intended for maximal triangles.

Let D be the cubic face dual. Any three specified primal edges
can simultaneously be avoided by an exactly-one selection,
**unless** their three dual edges F satisfy one of these tests:
1. F is the set of all three edges of a single face.
2. D has an independent set U with |U|=|V(D)|/2−1 and F
   consists of the three edges induced by its complement.

Neither test is redundant: the second gives a forbidden
three-edge **path**, not a face, on every odd bipyramid.
This is a restriction on Weil's certificate with prescribed
blue edges, not a counterexample to #151.

## The dual has no nontrivial three-edge cut

A dual cut is the mod-two sum of face boundaries. A cut of
size one would be a single nonloop primal edge, which cannot
have even degree at every primal vertex. A cut of size three
is necessarily a primal 3-cycle. Because all graph triangles
are faces, this 3-cycle is itself a face of the same component,
so the cut equals that face's dual star. In a connected graph
two vertex sets with the same cut are equal or complements.
Thus a size-three cut has a singleton side. No manifold
assumption at the primal vertices is needed.

## Equality in the odd-component count

An exactly-one selection is a perfect matching of D; prescribed
blue edges delete their duals. Suppose D−F has no perfect
matching. By [Tutte's factor theorem](https://doi.org/10.1112/jlms/s1-22.2.107)
there is a vertex set U such that D−F−U has at least |U|+2
odd components, since the excess has even parity. Let o
be their number. In the original D every such component
has an odd cut (sum degrees modulo two), and the cut has size
at least three. Every edge from one of these components to
U costs one incidence, and there are at most 3|U| such
incidences. All remaining cut edges are deleted, which
contribute at most 2|F| incidences. Hence
```
3(|U|+2) ≤ 3o ≤ 3|U|+2|F| = 3(|U|+2).
```
All inequalities are equalities. Every odd component has
a cut of size three, all three deleted edges join pairs of
odd components, U is independent, and all edges from U
reach odd components. Any even component would then have
no edges to the rest of the original connected dual: it
cannot meet U or be incident to a deleted edge. So there
are no even components.

If some odd component is not a singleton, its cut's other
side is a singleton. The graph after edge deletions must
then have two odd components and U must be empty. This
is the first test. Otherwise all odd components are
singletons. There are |U|+2 of them and the three deleted
edges are exactly the edges within that complement:
this is the second test. Conversely the first test
isolates a face, and the second leaves a bipartition with
unequal sides, so both prohibit perfect matchings.

The same incidence estimate, combined with the Tutte–Berge
formula, bounds the unmatched count after deleting k edges
of any connected bridgeless cubic graph by 2⌊k/3⌋. The
closed thin hypothesis is needed for the sharper description
of equality at k=3, not for this general bound.

## Odd bipyramids: exactly 4n fatal triples

Take a cycle of odd length n≥5 and add two nonadjacent
apices, each joined to every cycle vertex. Every edge is
in exactly two graph triangles. The face dual is the
circular prism (two n-cycles with n joining rungs).
An independent set of n−1 dual vertices occupies exactly
one vertex on all but one rung. Along the n−1 occupied
rungs its side alternates, so for each omitted rung there
are exactly two choices. The three edges among complementary
vertices are the omitted rung and one rail edge at each
of its endpoints, in opposite directions around the rails.
These constitute a three-edge path. In primal coordinates,
they are the path from the first apex through the two
endpoints of the exposed equatorial edge to the second
apex. The 2n path triples are all distinct; the 2n face
stars are distinct and disjoint from them. There are no
other fatal triples by the theorem.

```js
for(let n=5;n<=13;n+=2){
 const E=[];
 for(let i=0;i<n;i++){E.push([i,(i+1)%n],[n+i,n+(i+1)%n],[i,n+i]);}
 function perfect(x,y,z){
  const A=Array(2*n).fill(0);
  for(let i=0;i<E.length;i++)if(i!==x&&i!==y&&i!==z){const [u,v]=E[i];A[u]|=1<<v;A[v]|=1<<u;}
  function pm(S){if(!S)return true;let v=31-Math.clz32(S&-S),B=A[v]&S;
   for(;B;B&=B-1)if(pm(S^(1<<v)^(B&-B)))return true;return false;}
  return pm((1<<(2*n))-1);
 }
 let fatal=0,stars=0;
 for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)for(let k=j+1;k<E.length;k++)if(!perfect(i,j,k)){
   fatal++;if(E[i].some(v=>E[j].includes(v)&&E[k].includes(v)))stars++;
 }
 if(fatal!==4*n||stars!==2*n)throw Error([n,fatal,stars]);
 console.log({n,fatal,stars});
}
```
