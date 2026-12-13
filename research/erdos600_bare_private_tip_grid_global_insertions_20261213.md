# The bare private-tip grid can gain almost an entire cap-two extremal graph

Intake: [exact six-edge repair in a 2×2 private-tip cell](https://github.com/eliottcassidy2000/math/commit/f2a18b9a16668d47fb4f9405ed0940d7cc7f5f7a), [marked grids forced by density](https://github.com/eliottcassidy2000/math/commit/7d5ea6c1ff87923e3b5db4646de1e3ec9fb6dc7d), and [why induced shape does not control exterior witnesses](https://github.com/eliottcassidy2000/abstract-structures/commit/683fa01b3a7e0f6fb40e380dd7ba2774a0072ed8).

Take the bare h×b tipped biclique with h,b≥3 and T=hb tips. Write F₂(T) for the largest edge count on T vertices when every edge has one or two common neighbors (the cap-two maximum, i.e. e(T,3)−1 in the threshold notation). Starting from the bare grid and using insertions only, let G be the maximum gain, and G_tip the maximum allowing only tip-to-tip insertions. Then
```
(1−3(h+b−2)/(hb−1)) F₂(T) <= G_tip <= F₂(T)+T,
                                G       <= F₂(T)+2T.
```
When both sides tend to infinity, G_tip and G are each asymptotic to F₂(T). Thus disjoint 2×2 cells are far below the optimal global gain for this bare host. This is an extremal **insertion lemma for the named host**, not the Erdős #600 comparison of maxima.

## Lower bound: assign a supporting triangle, not a deletion price

Randomly label an optimal T-vertex cap-two graph H by the T tip positions. An unordered pair is forbidden if its two tip positions share a row or a column. The forbidden probability is α=(h+b−2)/(hb−1). Keep the union of all triangles of H whose three pairs are allowed; this graph is still cap two, and each kept edge is supported. For each old edge of H fix one supporting triangle in advance. The probability that all three of its pairs are allowed is at least 1−3α, by the union bound. Thus the expected kept edge count is at least (1−3α)F₂(T), which proves existence of the claimed labeling.

Insert the kept edges only among tips. No such edge joins two tips with a common old shore neighbor. Consequently no new triangle uses a shore, every original grid page survives unchanged, and all new pages occur inside the added tip graph. The construction needs no access to an auxiliary vertex outside the grid.

## Upper bound: spend old cross pages and count the residual arm pages

No new edge within a shore is allowed, since it starts with at least three old witnesses on the other shore. Every new tip-to-shore spoke with tip (i,j) and foreign endpoint a_i' necessarily creates the triangle through the tip's original opposite shore b_j. It consumes the spare page on the cross edge a_i'b_j and one spare page of the old arm to b_j. The symmetric statement holds for a foreign column endpoint. If s is the number of foreign spokes, then s≤T (all the charged cross edges must be distinct). The s designated triangles are distinct and each charges one old arm and one new spoke.

All other mixed triangles of relevance here have two tips and one shore vertex. Each consumes two tip-to-shore arm pages. The original 2T arms have at most 2T spare pages, of which the designated triangles spend s. Each of the s new spokes already has its designated page and has at most one more. Hence at most T two-tip/one-shore triangles can occur even when foreign spokes are allowed.

A new tip edge not having a tip-only triangle must have one of those mixed triangles, and each mixed triangle supports just one such edge. There are therefore at most T such tip edges. Discard them: none was in a tip-only triangle, so the remaining tip graph still has a triangle on every edge and has at most F₂(T) edges. Add back at most T unsupported-inside tip edges and at most T foreign spokes. If foreign spokes are forbidden, only the first T error remains. Since F₂(T)/T diverges (already elementary tensor constructions suffice), these additive errors are lower order.

The transfer that fails in an arbitrary host is precisely the lower bound's no-old-shore-witness argument: being in different grid rows and columns removes old *shore* witnesses, not common neighbors in the ambient graph. The exterior shield is a direct counterexample to dropping that distinction.

## Exact survival probability, including skinny grids

The union bound can be replaced by the exact factor `(h)_3(b)_3/(hb)_3` in the lower bound. An ordered triple of tips is clean iff it chooses three distinct row labels and three distinct column labels; there are (h)_3(b)_3 such ordered triples among (hb)_3. This gives a positive asymptotic fraction (h−1)(h−2)/h² of the unconstrained cap-two maximum even with just a fixed h≥3 rows and b→∞ (for h=3 the fraction is 2/9). With two rows this particular pure tip-triangle mechanism necessarily disappears, so the shore-supported menu or another construction is needed.
