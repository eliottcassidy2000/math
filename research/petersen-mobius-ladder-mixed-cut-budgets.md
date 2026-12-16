# Arbitrary cut detection on Petersen and Möbius ladder patches

In each of finitely many disjoint patches, put arbitrary vertex labels in F₂. A physical edge may be read once and returns the XOR of its endpoint labels. At most one report globally is wrong. Decide whether **every patch is constant**; there is no promise that only one patch is nonconstant in a positive instance. The signal on a nonconstant patch is a nonempty cut. This is a pooled-edge model, not a claim that a multiplication-table cell realizes the query.

A patch can be Petersen, or a Möbius ladder on an even n≥4 (the n-cycle with all opposite pairs joined). Write B for 11 per Petersen patch plus n per ladder. Then:

* The exact fixed budget is every physical edge: 15 per Petersen and 3n/2 per ladder.
* The exact adaptive budget is **B+2 if all patches are ladders**, and **B+1 as soon as there is a Petersen patch**.

Thus a Petersen patch at the end saves one read **relative to the sum of the all-zero budgets** when mixed with Hamiltonian ladders. A single Petersen is the [15 versus 12 arbitrary-cut model](https://github.com/eliottcassidy2000/math/blob/fdce6ec19750c50ae18c199da97b5ed3ff8ef0fb/research/petersen-pooled-cut-one-fault-exact-twelve-reads.md). The disjoint Petersen-only family has exact 15G and 11G+1 irrespective of how many patches may be active. The [named seam model](https://github.com/eliottcassidy2000/math/blob/ab4a37968094d077676a68f89b6ebe6d12bd5657/research/collatz-petersen-three-seam-tetrahedral-read-budget.md) instead reads matching incidences and promises precisely a pair of switched seams; its tariffs are different.

## Lower bounds

Fixed: even a singleton cut must differ from the null in at least three selected edges. Every vertex has degree three, so every edge is forced. The full bank works by three-edge-connectivity; for a ladder, the cycle supplies at least two crossings, and the argument below supplies a chord if there are exactly two. For Petersen the 511 nonempty cuts up to complement are checked by the certificate below.

Adaptive: an all-zero prefix cannot certify the null until the read subgraph in every patch is spanning, connected and bridgeless. Equivalently, every cut meets at least two read edges. This takes n edges for a ladder. It takes at least 11 for Petersen, because a connected bridgeless spanning graph on 10 vertices and 10 edges would be a Hamiltonian cycle. Such a cycle would use two or four spokes. With two spokes, the endpoint indices must be consecutive both on the outer cycle (difference ±1 mod 5) and on the inner one (±2 mod 5). With four spokes, rotate the omitted spoke to index 0. Each pentagon then contributes two paths pairing {1,4} and {2,3}: the 0-vertex must use both rim edges, and the two remaining ends are joined to one another. Thus the chosen edges form two cycles, not one.

Follow the all-zero transcript to the **first** moment t where all cuts meet at least two reads. At least one cut goes from one crossing to two on that query. Changing just its answer to 1 leaves both that cut and the null possible with one error each, so worst-case cost is at least t+1≥B+1.

If all patches are ladders and t>B, this already gives B+2. If t=B, each read subgraph is a Hamiltonian cycle (not necessarily the reference one). Change the last answer, on edge uv, to 1. The singleton cuts at u and v, and the null, are all possible with one error each. Their error is now spent. No unused physical edge meets both singleton cuts (that would have to be uv itself). One more question cannot distinguish the null from both. This proves B+2.

## Upper bounds

**Ladder:** scan the reference cycle. All zeros rule out a cut in this patch. Two reported ones rule out the null globally. With a single reported one at e=uv, a compatible nonempty cut has exactly two crossings of the reference cycle, one being e. Delete e and list the path as 0,1,…,n−1 with u=0 and v=n−1. The two labels of any compatible cut must switch at one path seam j|j+1. The chords from u and v span [0,n/2] and [n/2−1,n−1] in these coordinates. Every path seam lies strictly between the vertices of at least one chord, in the sense that its vertices are in different sides of the seam. Ask both chords. The null and all compatible cuts have already spent their fault; these answers distinguish them. This same argument proves the full bank has at least three actual crossings for any nonempty cut.

**Petersen:** use the all-zero order in the certificate below. It clears the patch in 11 reads. If a first one appears, the listed additional edges either yield a second reported one (global positive), or rule out every compatible cut in this patch, using at most 12 reads total. The certificate's key inequality: write S for all queried-zero edges (prefix plus extras) and e for the single reported-one edge. Every nonempty cut C has |C∩S|≥1+1[e∈C]. Therefore the one-1 transcript is at distance at least two from each nonempty cut in this patch.

Order the ladders before the Petersen patches. Until a 1 appears, do the all-zero scan of each patch. Once it appears, finish the indicated local test. If that test does not produce another 1, earlier patches and the current patch are cleared. In the still untouched patches the one fault would already be spent under the null and under any remaining positive hypothesis (the cleared patch could only have produced its 1 by error). A spanning tree per untouched patch suffices, with any 1 there certifying positive. The surcharge is at most +2 for the first 1 in a ladder, +1 for Petersen. If there is any Petersen and the first 1 comes from a ladder, each untouched Petersen now costs 9 rather than 11, saving 2. Later first ones cost at most +1. Neither this argument nor the local certificates assume a unique nonconstant patch.

## Petersen replay certificate

For i=0,…,4, edges 3i, 3i+1, 3i+2 join (i,i+1 mod 5), (i,5+i), and (5+i,5+(i+2 mod 5)), respectively. All-zero order:
```
0 1 2 3 4 5 6 9 8 13 10
```
At the first 1, add only the corresponding list (stop early on a second 1):
```
0:  1 2 3 4 5 7 8 9 10 12
1:  2 4 5 6 7 8 9 11 12
2:  3 4 7 8 9 10 11 13
3:  4 5 6 7 8 9 10
4:  5 6 8 9 10 14
5:  9 10 11 13 14
6:  7 8 9 10 12
9:  10 12 13 14
8:  7 13 14
13: 12 14
10: 11
```
Independently checked all 511 nonzero masks on vertices 0,…,8 with bit 9 set to zero. For each cut check its full-bank weight ≥3 and all-zero-bank weight ≥2; for each first-one branch (5,621 comparisons total), check distinct addresses, size ≤12, and the inequality above. Also checked the chord assertion at both possible reported-one edges of every two-cycle-crossing cut for ladder orders 4 through 16 (742 comparisons).

A physical fault upstream of a pooled XOR, or arbitrary labels on the two sheets of a dodecahedral cover, is not an edge-report fault in this model. Neither the result nor the certificate constructs a physical Collatz bank.
