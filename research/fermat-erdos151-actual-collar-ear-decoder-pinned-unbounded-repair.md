# Physical receiver recoloring: exact cut closure, ear decoder, unbounded marked repair

2026-12-22. The target is the degree-nine triangle-bichromatic selector route to Erdős #151. This does not prove the general selector theorem or the original unrestricted problem.

## 1. Exact cut decoder with fixed seams

Let the colored host exterior have no monochromatic triangle. Choose mutable M meeting every triangle in at most two edges (in particular, any subset of a vertex cut). In each triangle let s be the minority edge and a,b the majority edges. A flip set fails precisely when its intersection with this triangle equals {s} or {a,b}. Consequently:

* if s is mutable but both majority edges are fixed, forbid s;
* if both s and one majority edge a are mutable, add implication s→a;
* if the two majority edges are mutable but s fixed, mark them incompatible.

For required flips R and unchanged P, take the forward implication closure C of R. A legal recoloring with these marks exists iff C avoids P, all forbidden edges and every incompatible pair. Every legal solution must include C and C itself works. It is the unique inclusion-minimal solution and minimum for every nonnegative additive flip cost. Reverse topological order of the SCC condensation gives a legal execution by simultaneous SCC flips; an SCC of size>1 cannot be switched using strictly single flips inside this M. This constructs the second legal word, complementing [Littlewood's interval lemma and ten-edge receiver bank](https://github.com/eliottcassidy2000/math/blob/93066285dc6cd249acb88f278a1cf9b76e90e41a/research/littlewood-erdos151-six-spoke-antipodal-hexagon-and-movable-edge-budget.md), which starts with two legal words.

## 2. Exact minimum cost for arbitrary ear-extension exteriors

Starting from an exterior G_0, repeatedly add a new vertex adjacent to exactly the two endpoints of a previously present edge. Each added triangle has a parent edge e and two newly created child edges a,b; repeated ears on one edge are allowed. The edge/ear incidence structure outside G_0 is thus a rooted forest. Give each added edge nonnegative flip cost w(e) and permit arbitrary protected added edges. Define D(e) for an edge in that forest to be the minimum cost of a legal change in its descendant subtree, conditional on flipping e, with e's own cost included. Set D(e)=infinity for pinned edges; otherwise, recursively,
```
D(e) = w(e) + sum_{ears T descending directly from e, e minority in T} min(D(a_T),D(b_T)).
```
An unflipped root needs no descendant flips (cost zero). Proof: if e flips and is majority, both children held fixed already give a legal triangle. If e flips and is minority, at least one child must flip; flipping just one suffices. Descendant branches are disjoint, so the least child cost is attainable and mandatory. A child absent from the chosen solution has its entire descendant subtree unchanged. Full three-edge flips can never be essential in an unpinned descendant tree. The recurrence therefore gives an exact optimum, not just an upper bound. If a prescribed legal base flip set is bipartite, the minimum repair also has bipartite support: color each new vertex as needed for the single newly chosen child edge to cross; an unchanged or isolated child imposes no condition. Thus any legal base cut repair with finite D extends to a cut repair on the ear completion. This proves the physical selector extension for *all* such ear completions of the known repairable base collar, with no general graph-completion claim.

## 3. Actual isolated-high-triangle collar family with unbounded pinned cost

Use the [15-vertex physical obstruction](https://github.com/eliottcassidy2000/math/commit/78c73a95edcf35a299bdeffeefa8a8ca2ff2e4a4). Its original exterior and interior marked edges are given below. The old frozen color admits no three-star extension, but flipping e_0=0–4 does, as the explicit interior assignment shows. Protect the other 23 old exterior edges. For any m≥2 add m−1 vertices to create a path v_0=0, v_1=4, v_2=15, v_3=16,...,v_m=13+m. Add consecutive edges e_i=v_i v_(i+1) of color i mod 2 and distance-two chords c_i=v_i v_(i+2) of color (i+1) mod2. The old edge e_0 is already present. Protect all c_i. This is an ear completion.

Every new triangle is exactly {e_i,e_(i+1),c_i}; in it e_i is minority. Since the chord is fixed, e_i→e_(i+1). The consecutive edges form an alternating vertex cut, and all valid mutable flip sets are precisely the m+1 suffixes. To extend the central three stars the original exterior must change, so e_0 must flip; then *all m consecutive edges must flip*, not just their first bounded-radius portion. The minimum pinned repair cost is exactly m. The same explicit inner extension works at every m. If the new chords are NOT protected, the exact minimum is two: flip e_0 and c_0 only. The minority triangle requires at least one additional flip, and c_0 has no other exterior triangle. The distinction matters: this is not an obstruction to unpinned global colorability.

The full physical graph remains K4-free, maximum degree 9 and page cap 4. Original endpoints 0,4 have degree 6, increased by at most 1,2 respectively; new vertices have degree at most 4; no added vertex sees any central vertex, so all central links and their isolated four-page triangle are unchanged. The original target edge acquires one page, originally one, while each added edge lies in at most two triangles. All new triangles have a fresh vertex and cannot contain a K4. Exact replay for m=2,3,4,5,8,12,16,32,64,128 verified all caps and both repairs, enumerating every marked cut flip set through m≤16. The proof above applies at every m.

The base frozen edges (pairs and colors) and repaired inner certificate:
```json
[["1,4",1],["0,4",0],["2,5",1],["5,9",0],["2,3",0],["3,9",1],["1,9",0],["0,9",1],["2,8",1],["0,8",0],["1,7",1],["7,10",0],["1,6",0],["6,10",1],["2,10",0],["0,10",1],["3,6",1],["4,6",0],["5,8",0],["8,11",1],["5,7",1],["7,11",0],["3,11",0],["4,11",1]]
[["12,13",0],["12,14",1],["13,14",0],["0,12",0],["0,13",1],["1,12",1],["1,13",0],["2,12",1],["2,13",1],["3,12",0],["3,14",1],["4,12",0],["4,14",1],["5,12",0],["5,14",0],["6,13",1],["6,14",0],["7,13",1],["7,14",1],["8,13",0],["8,14",1],["9,12",1],["10,13",0],["11,14",0]]
```
To replay, construct the old graph from the union of these two lists (the second gives the edge set and repaired colors). Enumerate triangles and four-cliques; extend by the path and chords as above. Hold the original 23 old edges and chords fixed, enumerate suffixes or compute implication closure, and evaluate the displayed interior certificate after flipping e_0. With e_0 held fixed, the base 15-vertex obstruction's original exact no-extension calculation still applies since the induced base is unchanged.

## 4. Historical bridges

- [Gold32 bridge erasures](https://github.com/eliottcassidy2000/math/commit/251c481beb494e23ed88fa6aeb4ab904ec05699b): a local bridge endpoint is less information than the actual permitted route. Here pins distinguish a minimum cost of 2 from m.
- [Chan–Pak folded-state inverse](https://github.com/eliottcassidy2000/math/commit/a575204124c470993c8ac5840bb00b031b0ae9b0): an actual marked tail is not a repaintable numerical boundary. The necessary consecutive suffix is the literal named sidecar.
- [Erdős–Straus CRT forest credits](https://github.com/eliottcassidy2000/math/commit/be02b40cb52fdac480cc058ba9a3626d61ee5779): independent forest branches allow exact bookkeeping while cyclic overlaps demand extra control. The ear DP is exact because it does not charge a shared descendant twice.

Poveda's cover/onto decoder separation is a useful analogy: the receiver atlas covers possibilities, but the closure and DP produce the actual physical recoloring. The real task is to find a movable cut or analogous low-complexity host decomposition for each remaining central-plus-private collar; this note does not assert that one always exists.
