# Six arbitrarily placed free edges at order 40 and degree nine

**Theorem.** If G has maximum degree 9, at least 40 vertices, and at most six edges lying in no triangle (free edges), some degree-nine open neighborhood extends by one vertex to a safe ten-set. A safe set avoids every ambient maximal clique of size at least two.

[Hardy's unmarked-center proof](https://github.com/eliottcassidy2000/math/commit/14fa701cbb8a5adb8fda2fbb781bf325d235b41e) covers the case where all free edges miss the degree-nine vertices. We close the complementary case, without assuming the free edges are disjoint or that G is near-regular. This is a restricted result for [Erdős #151](https://www.erdosproblems.com/latex/151), not a claim on seven arbitrary free edges or an unrestricted solution.

## The marked link still has a full-degree twin pair

Assume no degree-nine open neighborhood extends. Choose a degree-nine vertex v incident to t≥1 free edges. Let S=N(v), U=V(G) minus (S union {v}), and L the nonisolated sites in G[S]. The isolated sites are precisely the t free neighbors of v. An exceptional exterior site has a free edge to S; let b count these, so b≤6−t. Every other exterior site must see a link edge (otherwise it extends safely). Thus 2(30−(6−t))≤7(9−t), excluding t≥2. Write x for the unique isolated site, so |L|=8.

Let e be the number of link edges on L, Δ the total ambient degree deficit there, and E the incidence surplus into L: charge k_w−2 for an ordinary exterior site with k_w neighbors in L, and all k_w for an exceptional one. Counting gives
```
Δ+E+2(e−4) ≤ 2b−4 ≤ 6.
```
There are no isolated sites in L, so 4≤e≤7 and b≥2. At each ordinary exterior site designate one witnessing link edge; E counts undesignated incidences plus all exceptional incidences.

Two charges will be used jointly.
- An isolated edge ac of the link that fails to be a pair of full-degree true twins costs **at least two distinct units** of Δ+E on its own endpoints (as in [Hardy's five-edge proof](https://github.com/eliottcassidy2000/math/commit/f74e91012da55d028fc3f1fdf8104dd59e8a8263)). If they have w common exterior neighbors, their two deficiencies and private incidences sum to 2(7−w). Each private incidence is outside its owner's designated link edge or is exceptional. Pairs are full-degree twins exactly when w=7.
- A leaf whose link neighbor is not a leaf costs one unit of Δ+E on the leaf itself. If deficient, charge its deficiency; otherwise it sends seven exterior incidences and its parent sends at most six, so some incidence missing the parent must be undesignated or exceptional. These leaf charges apply only outside isolated link edges and hence cannot reuse any isolated-pair charges.

If e=4, there are four isolated pairs and at most six units, so at least one survives. If e=5, the residual degree excess from one is two. A P₃ component is impossible: its leaf cross-incidences exceed its center's by at least 8−Δ, while designated edges balance the difference (any other component contributes zero) and surplus pays at most E. This would need Δ+E≥8, above four. No cycle fits excess two. Thus there is one four-vertex tree and two isolated pairs. Its two active leaves spend at least two units, leaving at most two to spoil the pairs. If e=6, the total residual excess is four and Δ+E≤2. Any tree other than an isolated pair has at least two active leaves; if there is such a tree, it spends the whole budget, and at least one isolated pair exists (that tree contributes its size minus two to excess, other non-pair components are cyclic and contribute at least their sizes). If there is no such tree, non-pair components are cyclic and use at most four vertices; two isolated pairs and a two-unit budget leave a survivor. Finally e=7 allows no active leaves. Non-pair components are cyclic and use at most six sites, leaving an isolated pair which cannot be spoiled. This exhausts the ledger.

## The receiving-link equality pays an extra incidence

Take full-degree twins a,c from an isolated pair of L, with seven common exterior neighbors W. Then N(a)={c,v} union W; c has no incident free edge, neither does a, and c is universal in this link. Its link excess X_a=2e(G[N(a)])−9 is at least seven. At the new center let b_a be the number of exceptional exterior sites and E_a the ordinary-plus-exceptional incidence surplus. Basic cross counting gives
```
X_a + E_a ≤ 3+2b_a,   E_a≥b_a.
```
In particular b_a≥4.

At the old center keep one marked free edge for each of the b distinct exceptional exterior sites. If one of these selected edges crosses the new link boundary, its old exterior endpoint must lie in W: the only old L site in the new link is c, which has no free edge. Each such crossing uses two units of the old E (the old exterior endpoint sees both twins). Let s be the number of selected crossings. There are at most 5−b unselected free edges besides vx and the selected ones. Hence
```
b_a ≤ 1+(5−b)+s,   s≤floor(E/2)≤b−2,
```
so b_a≤4. Here is the additional debit: for any selected crossing, its old L endpoint is outside the new closed neighborhood and sees **both** v and the old exterior endpoint in W, the second contact being free. Thus this particular new exceptional site has at least two link neighbors, so E_a>b_a as soon as s>0. This contradicts X_a≥7 and b_a≤4. It does not matter if several selected crossings mark the same new exterior site; one extra incidence suffices.

It follows that s=0 and b=2, since b_a≥4. The old ledger now forces e=4, Δ=E=0: all four isolated link pairs are full-degree twins. They have disjoint exterior buckets, since all ordinary sites see exactly two L-neighbors and exceptional sites see none. There are at most three unselected free edges besides vx and the two selected ones. Each can touch at most two buckets, so among four buckets one receives at most one such contact. Switch to a twin from that bucket. No selected edge crosses its link (E=0); vx and at most one unselected edge can cross. This gives b_a≤2, contradicting the same universal-neighbor bound. Thus the marked case also extends.

The reusable distinction is two-ledger accounting: a crossing that needs two old incidences to survive the center change also creates one *nonbaseline* receiving incidence. Charging only the first loses the six-edge equality.

## General odd-degree gain and independent marked proof

[Ramanujan independently closed the marked degree-nine case](https://github.com/eliottcassidy2000/each-problem/blob/8c7eae8c3368b35a5b7d095de425d7ebbe1c63c6/erdos-151/six-free-edges-maximum-endpoint-order-forty.md) using usable parent/leaves rather than requiring an isolated twin pair at the first center.

For **any f≥7 and d≥max(f+4,2f−3)**, with n≥floor(d²/2) and at most f arbitrary free edges, a maximum-neighborhood extension exists. Only the new degree d=2f−3, odd and ≥11, needs checking beyond [Hardy's existing general bound](https://github.com/eliottcassidy2000/math/commit/f74e91012da55d028fc3f1fdf8104dd59e8a8263). The unmarked case follows from the earlier active-leaf proof at d≥f+4. At a marked center the incidence difference for t=2 is at least 2d−2f−3>0 and only increases for more incident marks, so t=1. Now L has d−1 vertices and
```
Δ+E+2(e−(d−1)/2) ≤ 2b+5−d ≤ 6,    b≤f−1.
```
The same isolated-pair argument applies: excesses 0,2,4,6 from minimum degree one have the same non-pair structural budgets, but at least as many pairs because |L|≥10. In the excess-two case a P₃ would require Δ+E≥d−1>4, by its leaf incidence difference. All other pair and leaf charges remain exactly two or one, respectively. At a full-degree true twin the new universal neighbor gives X_a≥d−2. Counting one edge per old exception as above gives b_a≤f+floor((5−d)/2)=4. The new basic ledger has X_a≤3+b_a≤7<d−2. This contradicts d≥11 without using the degree-nine equality debit. The gain is one extra odd degree at each such free-edge budget.

Three older draws: [March Paley rank shift](https://github.com/eliottcassidy2000/math/commit/ada35efb49fcc995b684f637fea28fd7e514d26b) distinguishes a propagated charge from the original local perturbation; [July leaf-graded arborescence](https://github.com/eliottcassidy2000/math/commit/1f798787cf6b3d8549ccb0fbdfa3555fd3e68ca1) suggests counting leaf obligations separately from the internal part; and [November symmetry-preserving center probes](https://github.com/eliottcassidy2000/math/commit/a88b803110a7abb1571be737b1e9c05761e7afa6) suggests checking whether the new center sees the same register. None of those archives supplies a graph bound directly.
