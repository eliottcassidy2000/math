# Erdős #151: five arbitrary free edges at order 40

An edge is free if it lies in no triangle, and a set is safe if it contains no ambient-maximal clique of size at least two. **Theorem.** If G has maximum degree 9, at least 40 vertices and at most five free edges, some maximum-degree neighborhood extends by one vertex to a safe ten-set. There is no placement restriction. This advances the [four-edge result](https://github.com/eliottcassidy2000/math/commit/d36282080415c72a6f6af040b521835413d85f30), and removes disjointness from the previous [five-edge result](https://github.com/eliottcassidy2000/math/commit/ad071031d947f1db4f9d9c0dc56e205ab3c62693). The [six-edge matching case](https://github.com/eliottcassidy2000/math/commit/7e95f956527b6614fbc762985fefd68fc55b96d8) and [six-edge regular case](https://github.com/eliottcassidy2000/math/commit/05ddb4b5ce4edfd77f1c97569b08692f4b009a33) use different restrictions.

Assume no degree-nine neighborhood extends safely. For a center v of degree nine, write S=N(v), U outside S∪{v}, F=G[S], and let b count exterior vertices meeting S via a free edge. Call them exceptional. Every ordinary exterior vertex sees an edge of F, else giving a safe extension. In particular |U|≥30.

## No free edge touches any degree-nine center

This is the d=k+4 case of the [active-leaf receiving proof](https://github.com/eliottcassidy2000/math/commit/d36282080415c72a6f6af040b521835413d85f30). Here is the specialized calculation. The link has no isolated site. Let h be free crossings between S and U, let Δ be total degree deficiency in S, X=2|E(F)|−9, and E the sum of all exterior S-degrees at exceptional sites and ordinary S-degrees minus two elsewhere. Then
```
Δ+E+X ≤ 3+2b,   E≥h≥b,   X≥1.
```
For h>0, Δ≥1, so E−h≤1+b≤6; for h=0, E≤2. A full-degree leaf of the link sees seven exterior vertices. If all seven were exceptional or ordinary with more than two S-neighbors, they would all spend at least one unit of E−h (an exceptional contact at a high-degree leaf cannot be free). Therefore the leaf has a witness w with exactly two S-neighbors and no free edge to S.

Draw an arrow from v to every such full-degree leaf a. In the receiving link at a, v itself is a full-degree leaf and has a nonleaf neighbor (the witness w makes an edge at that neighbor). A full-degree active leaf spends one unit of E−h in that link: it has seven exterior contacts, its parent at most six, so there is a contact not seeing the parent. Any such contact is outside the ordinary witness's witnessing link edge or is a nonfree exceptional incidence. Different leaves spend distinct contact incidences. Thus the indegree is at most E−h. At most X sites can be nonleaves, and at most Δ leaves can be deficient, so outdegree minus indegree is at least 9−X−Δ−(E−h)≥6−b≥1. This is impossible in a finite directed graph.

## Some degree-nine center touches a free edge

Choose such v, and let t be the number of incident free edges. Its nonisolated link L has 9−t sites; each supplies at most seven exterior contacts, while the at least 30−(5−t) ordinary vertices require two apiece. For t≥2, (9−t)·7<2(25+t), impossible. Thus t=1; denote the unique isolated site by x. Let e=|E(F[L])|, Δ_L the deficiency of the eight sites of L, and E_L the exterior surplus counting only L contacts (two baseline at ordinary sites and zero at exceptional ones). Counting the contacts gives
```
Δ_L + E_L + 2(e−4) ≤ 2b−4,   2≤b≤4.
```

**An isolated link edge is spoiled only in pairs of budget units.** If ac is an isolated K₂ in F[L], let w be the number of their common exterior neighbors. Since v and their mate are their only other neighbors, their total deficiency plus the number of their private exterior incidences is exactly 2(7−w). Each private incidence spends E_L: at an ordinary site it is outside the chosen witnessing link edge, and at an exceptional site all L-contacts are charged. These charges are disjoint for distinct isolated edges. Thus any isolated edge not giving full-degree true twins costs at least two units of Δ_L+E_L.

There is always a full-degree twin pair:
- If e=4, L is a matching with four edges and Δ_L+E_L≤4, so at least two survive.
- If e=5, Δ_L+E_L≤2. There cannot be a P₃ component: exterior incidence at its two leaves minus incidence at its center totals at least 8−Δ_L, while ordinary witnesses charge at most their surplus and exceptional witnesses at most all their L contacts. Indeed a witness seeing the center can have at most two leaf incidences, and if it has both, the extra leaf costs surplus; without the center, its required link edge avoids both leaves. Thus a P₃ would give 8≤Δ_L+E_L. Also 2e−8=2, so there is no cyclic component, and the only forest profiles without a P₃ have a tree on four sites and two isolated edges. At least one edge survives.
- If e=6, Δ_L=E_L=0. There is no leaf attached to a nonleaf: such a leaf is full-degree, and one of its exterior contacts must miss its parent, costing E_L. After removing the isolated edges all remaining sites have degree at least two; there are at most 2e−8=4 of them. Thus there is an isolated edge, which cannot be spoiled.

## Switch to a twin and close the count

Choose a full-degree twin pair a,c in L. Its vertices cannot be incident to a free edge, as each edge at one twin is in a triangle with the other. In the link at a, the vertex c is universal, so X_a≥7. The basic link budget at a (which does not need deficiencies at marked endpoints) yields X_a≤3+b_a. Consequently b_a≥4.

For the opposite inequality, keep one marked crossing free edge for each of the old b exceptional vertices. Among these selected edges, one can cross the new link at a only if its old exterior endpoint sees a, hence both twins. The old L-endpoint cannot be in the new link: the only site of L in that link is c, and c has no free edge. Distinct selected edges have distinct old exterior endpoints, and each such crossing thus costs two units of E_L. In addition there is the old edge vx and at most 4−b unselected edges. Therefore
```
b_a ≤ 1 + floor(E_L/2) + (4−b) ≤ 1 + (b−2) + (4−b) = 3.
```
Contradiction. The key distinction is selecting one crossing edge per **distinct old exceptional vertex**; the argument never charges the same old contact twice when several free edges share an exterior endpoint.

The result makes no claim about six arbitrarily placed free edges or the unrestricted Erdős–Gallai problem.

## General boundary gain

The same proof gives the sufficient condition **k≥5 and d≥max(k+4,2k−2)** for at most k arbitrary free edges and n≥floor(d²/2). For d≥2k use the [preceding theorem](https://github.com/eliottcassidy2000/math/commit/d36282080415c72a6f6af040b521835413d85f30). Without touches, use its receiving-link bound d≥k+4. Thus there are two new degrees to check when a maximum-degree center meets a free edge.

If t≥2 incident free edges, the same incidence comparison contradicts no extension: the nonisolated sites send at most (d−t)(d−2), while ordinary exterior vertices demand at least d²−2d−c−2(k−t), c=2+(d mod 2). At t=2 the difference is 2d−2k−c>0, and it increases with t. Thus t=1.

- **Odd d=2k−1.** L has d−1 even sites; replace 4 by (d−1)/2 in the excess formula. The budget becomes Δ_L+E_L+2(e−(d−1)/2)≤2b+5−d≤4. At minimum e the link is a matching of at least four edges. With one more edge a P₃ is excluded by d−1>2, and the remaining nonmatching part is a single tree of order four, leaving at least two isolated edges. With two more edges there is no active leaf and the nonmatching part has at most four sites. The pair-spoil inequality now reads 2(d−2−w), so in all cases a full-degree twin pair exists. The same one-edge-per-exception charge gives b_a≤1+floor(E_L/2)+(k−1−b)≤k+floor((5−d)/2)=3.
- **Even d=2k−2.** L has odd size d−1, and the budget relative to its minimum e is Δ_L+E_L+2(e−d/2)≤2b+3−d≤3. At minimum e there is a P₃, excluded since its deficit d−1 exceeds three. With one extra edge the deficiency-plus-surplus budget is at most one. Every active leaf costs one unit: spend its own deficiency or a private exterior incidence, charged outside the ordinary witnessing edge. A nontrivial tree has at least two active leaves, so all nonmatching components are cyclic. Total excess from link degree one is three, so the only one is a triangle. There are isolated pairs and none can be spoiled at cost one. Switching to a full-degree twin now gives b_a≤k+floor((3−d)/2)=2.

In either parity the new link has excess X_a≥d−2 from its universal twin, contradicting X_a≤c+b_a. This gains one degree at k=5 and two degrees for every k≥6, without requiring the free edges to be disjoint.
