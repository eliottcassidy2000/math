# The unrestricted one-lie overhead for zero-margin grids has leading constant 2

For an n×n zero-margin grid over any nontrivial finite abelian group, let A(n) be the optimal worst-case number of coordinate reports to recover the entire grid when at most one report is wrong. Then
```
(n−1)^2 + 2 sqrt(n) − 9   ≤   A(n)
                           ≤   (n−1)^2 + 2 ceil(sqrt(n)) + ceil(log2(2n)) + 2 .
```
The upper bound is [the cut-first decoder](https://github.com/eliottcassidy2000/math/commit/64f8b81f0d67acd44172c9cc1a05e64f79481a14). The lower bound here allows every adaptive query order, including dependent reports **before** a spanning-tree complement has been gathered. It is distinct from the larger [tree-first constant 2√2](https://github.com/eliottcassidy2000/math/commit/18105095a3a074a552aacc580a76e5c192011710).

## Clean-branch accounting

Orient each cell edge from its row to its column and impose flow conservation. Let D=(n−1)^2 and write the overall budget as D+H. Follow the truthful all-zero branch. The currently unread graph is U. A first read of a nonbridge deletes one independent flow coordinate; a first read of a bridge splits a component without reducing the cycle dimension. A repeated read is also redundant. These are exact statements over arbitrary finite abelian groups: choose a tree basis per component, or solve prescribed vertex divergences by leaf stripping. The terminal unread graph is a forest (a hidden nonzero circulation otherwise survives). Hence exactly D information reads occurred, and at most H redundant reads occurred. Index redundant reads chronologically by t=1,2,...

A terminal unread tree on r row vertices and c column vertices has (r−1)(c−1) potential internal chords. Each of those edges must have been read twice: if read only once, a circulation on its fundamental cycle could be masked by a lie on that one report. Discard every terminal tree with r,c≥2. Since r+c≤4(r−1)(c−1) there, these discarded trees contain at most 4H vertices in total. The remaining components are stars or singletons. There are at most H+1 components, so their positive star leaf counts sum to at least 2n−5H−1.

## A star's birth creates an unavoidable repair bill

Take a positive terminal star A and choose its center (either endpoint is fine for a single edge). Its **birth** is the first clean bridge deletion at which the component containing A has only one vertex of the center's color. Before the split there were at least two vertices of that color, so the sibling component contains a vertex y of the center's color. The newborn component is a literal unread star, possibly with extra leaves beyond those of A. A newborn star has only one positive terminal descendant, because it has just one vertex on its center's side.

Suppose the birth is at redundant index t and the terminal star has l leaves. Corrupt the clean bridge reply to a fixed nonzero value. For each leaf x of A, the edge xy crosses the split and has already been read, including the bridge itself if applicable. Unless xy was read twice, it is a viable location of the sole lie. To see this, match the reported prefix except for xy, correcting it by exactly the amount that makes the net divergence of each child zero. A flow filling the unread components then exists. All candidates can have the **same** unread values outside the newborn star, because the opposite endpoint y and its divergence change are fixed. Within the star, the truthful value on a leaf edge changes only for its named leaf. Querying an already reported edge can likewise distinguish at most its named candidate.

Let q be the number of distinct edges across this split with at least two previous reads. At least l−q candidates remain. They have spent the lie, but a coordinate question can eliminate at most one under the adversary. If b independent first reads occurred before this bridge, the remaining D−b freely choosable flow coordinates are outside the star. They can be chosen **jointly and identically** for every candidate. A successful continuation must still acquire these D−b coordinates: fewer noncandidate, outside reads leave another completion even after the leaf is known. Reads distinguishing a candidate are star edges or already observed edges, neither of which reads an outside free coordinate. Adding the b+t prefix length gives
```
t + l ≤ H + q + 1 .
```
This is precisely where a lower bound for arbitrary interleaving needs more than a tree-first argument: it is not enough to charge a search until the component being searched has become acyclic.

## Two stars can be born at one split, but their total is charged once

If both children are births of terminal stars with l and m leaves, they are both unread stars. Apply the same dirty-bridge construction.

* When their centers have opposite colors, use all l×m cross-leaf pairs. The candidates are a rectangle of endpoints. Discard the column of any edge read twice, choosing the larger bank for those discards. If this empties that bank then l+m≤2q. Otherwise, a truthful leaf query tests one row or column and rereading an observed cell can test at most one point. An adversary can maintain a candidate rectangle whose sum of side lengths falls by at most one per test: on a point test, discard its row or column from a dimension of size at least two. Thus after losing at most q positions from one side, at least l+m−q−2 more search reads are needed.
* When their centers have the same color, the possible edges go from a leaf in either star to the other star's center. There are l+m distinct candidates before discarding the at most q twice-read edges. Each useful read tests one candidate: a leaf or a named edge. The signed correction at either child is fixed by the dirty cut, including when the two types of error edges have opposite directions.

In both cases the D−b free coordinates are common and outside both newborn stars, disjoint from the charged search reads. Hence **the sum of the two leaf counts is at most H−t+2q+2**, also when a bank was emptied (using t≤H). This same bound includes the single-star case.

## Summing the bills

Every positive terminal star has one birth, and at most two can be born at a single bridge split. Each twice-read edge can contribute to q at **only one** split, the first one putting its endpoints into different unread components. Thus the sum of all these q is at most H. Summing the one-or-two-star bound over redundant indices gives
```
2n−5H−1 ≤ total retained leaves
         ≤ sum_(t=1)^H (H−t+2) + 2H
         = H(H−1)/2 + 4H.
```
Consequently 4n≤H²+17H+2, which implies H≥2√n−9. No condition was imposed on how many dependent reads preceded the first information basis.

The proof uses a conserved-flow completion and a coordinate adversary, not a restriction on computational power or an assumption about typical errors. For randomized strategies required to succeed with certainty and with a worst-case cap, the same lower bound applies after fixing a seed that is correct for the finite input and reply space.
