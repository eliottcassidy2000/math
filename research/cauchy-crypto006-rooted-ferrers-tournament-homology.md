# One surviving Ferrers shore: integral H1 of arbitrary tournament transitive complexes

Ordered crypto-notes cycle 47/223, directory 000006, source manifest at a9d52cd52f439085d5bcb306a8c318cd258878e9. Manifest only; the following is independent pure combinatorial topology. Inspired by Neményi's tetrahedral relation theorem (f6974704674260f2f94399a3959d3514ba36c296, Slack 1798001811.312159), which checked rank ≤1 through six vertices. Here the bound and a rooted recognition criterion hold at every order.

## Exact theorem

Let X(T) be the simplicial complex of transitive subtournaments (only its 2-skeleton matters). Fix ANY vertex v. Let O={x:v→x}, I={y:y→v}. Form a bipartite graph B with edge xy iff x∈O,y∈I and x→y. Ignore isolated vertices. Mark an edge xy if either:

* some w∈O has y→w and x→w;
* some w∈I has w→x and w→y.

Then H1(X(T);Z) is free abelian on the **unmarked connected components of B**. There is at most one such component. Hence H1 is always 0 or Z, with no torsion, and a single arbitrary root suffices to determine which.

More precisely, every unmarked component is a Ferrers bipartite graph. For x,u∈O, if N(x) strictly contains N(u), and x belongs to the unmarked component, then u→x. Dually if y,w∈I and N(y) strictly contains N(w), with y in the component, then y→w. Here N is the neighborhood in the full B. The surviving component can be recognized directly by these orientation rules: for each of its edges enforce the two no-mark conditions above, or equivalently enforce u→x whenever N(x)\N(u) is nonempty and y→w whenever N(y)\N(w) is nonempty. These rules include vertices outside the component, not merely its internal staircase.

## Proof

The oriented edges of the complete 1-skeleton generate the cycle lattice with fundamental triangle boundaries [v,x,y] for all x,y≠v; this is an integral basis by taking the star at v as spanning tree. Filling all transitive triangles through v kills every generator except cyclic ones, which are precisely the directed cycles v→x→y→v, i.e. edges xy of B. Orient each surviving generator by that directed cycle.

For a triangle away from v its boundary is the signed sum of its three corresponding fundamental triangles. There are at most two B edges among its three pairs, since B is bipartite. A triangle containing two B edges is transitive: the shared vertex is either their common source or common sink. Its boundary identifies the two directed cyclic generators, with opposite coefficients. Every pair of adjacent B edges therefore yields exactly equality. A triangle with only one B edge xy contributes a relation killing that generator if and only if it is transitive. If its third vertex w is in O, the missing B edge gives y→w and transitivity is exactly x→w. If w is in I, it gives w→x, and transitivity is exactly w→y. These are the two marking rules. A triangle with zero B edges gives no relation. This presents H1 as the free group on unmarked components, integrally, without any division.

Now suppose xy and uw are edges of unmarked components. If x=u or y=w they are in the same component. Otherwise, if both cross edges xw and uy are absent, y→u and w→x. Unmarkedness of xy requires u→x (otherwise the first mark applies); unmarkedness of uw requires x→u. Contradiction. Thus at least one cross edge exists, linking the two edges. There can be at most one unmarked component, and the very same argument excludes an induced 2K2 within it. A bipartite graph without induced 2K2 has linearly ordered neighborhoods on each shore, proving the Ferrers description. For any x in that component, choose y∈N(x)\N(u). Since y→u, absence of first mark gives u→x. The dual argument gives y→w. Conversely those rules prevent either mark on each component edge. Done.

If H1=Z, the cochain that reads 1 on oriented B edges of the unique unmarked component, -1 on their reversals, and 0 elsewhere is an integral cocycle and primitive. Every cyclic triangle through v in that component evaluates to 1. Thus a named root star provides an exact global winding witness; the other components are null, even when they contain cyclic triangles. This is not a claim that all rank-one tournaments are locally transitive: n=5 already has 40 labeled rank-one examples with a killed cyclic triangle.

## Verification

Independent two calculations: (A) enumerate directed triangles, join pairs sharing an edge and kill triangles with a uniform external vertex; (B) for every pivot construct B, union adjacent edges, apply the above two marks. Exhaustive labeled tournaments at n=3,4,5,6 and 2,000 pseudorandom tournaments each at n=7,8,9,10 (32-bit LCG seed23, multiplier1664525, increment1013904223, high bit gives orientation). Both calculations agree at every pivot. 270,008 pivot checks, 316,193 pairs of alive B edges checked for the forbidden 2K2.

|n|boards|H1=Z|
|--:|--:|--:|
|3|8|2|
|4|64|24|
|5|1024|304|
|6|32768|4800|
|7|2000|91|
|8|2000|24|
|9|2000|7|
|10|2000|2|

Pseudocode for B (A is the 0/1 directed adjacency):
```
O = [x for x != v if A[v,x]]
I = [y for y != v if A[y,v]]
E = [(x,y) for x in O for y in I if A[x,y]]
union edges sharing either endpoint
for (x,y) in E:
    if any(A[y,w] and A[x,w] for w in O) or
       any(A[w,x] and A[w,y] for w in I):
        mark component(x,y)
return number of unmarked edge-components
```

## Three historical roots and structural transfer

* March 14 triangle-cone topology (4fd24f100a1fea116f863a0bac2e1927a04ee3e3): triangle-level topology is not a substitute for the Hamilton path invariant; the root cone now determines a *homology* invariant by integral elimination.
* March 16 {2,3,6} skip-triple tiling study (849cff3df53ee1ebdc1bb61dfbe145323a0836a4): nine cross-arcs between disjoint cyclic triples affect Hamilton counts. Here the corresponding local cross-rectangle has at least one occupied entry if both cycles survive.
* Integer atlas Ferrers decomposition families (5a24e2a1f5b22e2ae5b165fe2138d9263c7e3945): nested row sizes are forced, not assumed, for the unique topological surviving component. The abstract-structures card bisection-clones-and-triangle-parity-syndromes likewise warns that adjacency alone can discard triangle data; the two marks retain precisely the missing transitive-boundary constraints.

This supplies a sharp 2→3-dimensional dictionary: the local K4 realization of a relation is a staircase test at ANY named root. The full tournament homology question above is settled, but higher homology, Chan–Pak, Gilbreath and open Erdős questions are not solved by this result.
