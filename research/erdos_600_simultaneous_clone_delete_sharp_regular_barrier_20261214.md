# Erdős 600: a sharp batch-cloning barrier for regular cap-one graphs

A cap-one graph means every edge lies in exactly one triangle. In a d-regular cap-one graph, a simultaneous move deleting k vertices and cloning k other vertices once each, then clearing unsupported edges, cannot gain any edges if k≤d/2. For every k≥4 and even d≥2⌈k/2⌉, the best universal upper bound on the gain of this move is exactly
```
4 floor(k²/4) − kd/2.
```
This extends the [one-clone/one-delete ledger](https://github.com/eliottcassidy2000/each-problem/blob/59d6c744725e9f310ce3eca34ed7a501c52228f9/erdos-600/one-clone-one-delete-exact-gap.md). It gives a sharp barrier for this surgery, not a claim about the [extremal graphs in Erdős #600](https://www.erdosproblems.com/600).

## What the entire move measures

Let U be the deleted set and V the disjoint cloned set, each of size k. In the exact triangle deck, let T(U) count triangles meeting U, t(U) triangles entirely in U, and d_T(v;U) count triangles through v meeting U. Let G' be the surviving triangle-supported graph on the old undeleted vertices. The exact gain is
```
−3 T(U) + 2 sum_(v in V) (d(v)/2 − d_T(v;U)) + e(G'[V]).
```
A triangle touching U loses all its old edges, because it was their only witness. A surviving triangle with i cloned vertices contributes 2i+binom(i,2) new edges. Counting by triangle is exact: with nonadjacent clones, every new triangle projects to one old triangle. Every surviving edge has one or two witnesses (the multiplicity of its third vertex), so the output genuinely has cap two. This is a way to use the [rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): keep the witness fiber through simultaneous deletions, rather than approximating it by a degree histogram.

In a d-regular graph, inclusion–exclusion gives T(U)=kd/2−e(G[U])+t(U), because each edge carries exactly one triangle. Hence the gain is bounded above by
```
−kd/2 + 3(e(G[U])−t(U)) + e(G[V]).
```
Remove one edge of each internal triangle in G[U]. These triangles are edge-disjoint, and the result is triangle-free, giving e(G[U])−t(U)≤floor(k²/4). For k≥4, e(G[V])≤floor(k²/4) as well: if it contains a triangle, each exterior vertex touches at most one vertex of that triangle, so deleting the triangle loses at most k edges. Induct from k=4,5,6 (using the trivial internal bounds on 1,2,3 vertices; k=4 also follows directly from excluding a diamond). The remaining case is triangle-free, so use Mantel. The formula follows. At k=1,2,3 the universal upper bounds are −d/2, 4−d, and 9−3d/2, respectively, and none can give a positive gain if k≤d/2.

## Why the bound is sharp even with exact regularity

Start with two disjoint copies of a balanced complete bipartite graph on k vertices; these original k-sets will host U and V. Complete every bipartite edge to a triangle using a fresh private vertex. This gives exactly one triangle on each edge and degrees at most 2⌈k/2⌉, but not yet regularity.

There is an elementary regularization that preserves the marked old graph in any one copy. If v currently lies in s(v) triangles, take identical copies indexed by words in {0,1,2}^L, with L=max_v(d/2−s(v)). For each original v, in its copy fiber add every 3-point coordinate line in the first d/2−s(v) coordinates as a triangle. The new degree of each copy of v is d. Each edge inside a fiber sees exactly one triangle: different line dimensions cannot form a triangle. Old edges change the original vertex but preserve the word, and new edges preserve the original vertex but change the word. A triangle cannot mix edge types, since it would have to change each varied coordinate kind at least twice to close. Thus the graph stays cap one with the chosen old-copy U and V anticomplete. The added triangles meet each of those marked sets in at most one vertex and do not change their induced graphs.

Both marked induced graphs have floor(k²/4) edges and no triangle. No triangle through V meets U. The exact ledger now achieves the upper bound. For even k the gain is k(k−d/2), so the sign threshold cannot improve in general. Seven small-parameter replays checked regularity, the one-witness condition, and the gain directly: (k,d,gain)=(4,6,4),(4,8,0),(4,10,−4),(5,6,9),(5,10,−1),(6,12,0),(6,14,−6).

The regular examples are not asserted to be extremal. The implication for a regular extremizer is a necessary size of surgery, not that any batch above half the degree succeeds on it.
