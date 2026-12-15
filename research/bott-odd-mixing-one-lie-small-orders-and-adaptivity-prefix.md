# Odd mixing graphs with one lie: orders 5, 7, 9 and a forced early adaptation

The [even-order solution and matching upper strategy](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md) leave a one-query gap for odd n. For n=5,7,9 the optimum is the upper endpoint, **10, 20, 34** respectively. At any odd n≥5 a strategy attaining the lower endpoint would have to adapt **before its last three probes**: a fixed prefix leaving only three adaptive reads cannot work, even with named edge repeats. This does not close the unrestricted gap for n≥11.

Fix the feasible odd boundary; the inputs are an affine coset of the cycle space. Put E=binom(n,2), n=2m+1, and K=E−m. The matching strategy costs at most K+2.

## Small odd orders

A fixed-boundary graph has 2^(E−n+1) possible edge words. At depth q, each input has q+1 distinct possible transcripts (truthful, or the first and only lie at any of the q positions). Padding shorter algorithms does not change the bound because input decoding still has to be unique. Thus
```
(q+1) · 2^(E−n+1) ≤ 2^q.
```
At q=K+1 this simplifies to K+2≤2^(m+1). It fails at n=5,7,9: the respective comparisons are 10>8, 20>16, and 34>32. The n=5 case also follows from [the small tetrahedral census](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md); the same argument adds the next two odd cases.

## What every low-budget truthful prefix must look like

Suppose K+1 total probes suffice. Consider the truthful transcript after K−1 probes and let U be the graph of unqueried edges. Let β(U) be its cycle rank. Exactly 2^β(U) graphs match the prefix with no errors. If β(U)>0, two remaining probes are impossible: each of at least two truthful possibilities needs three transcripts for no lie or one lie in those two positions, but only four binary transcripts exist. Thus U is a forest.

A read-once edge inside a component of U gives a distinct possible input with its one lie already used: toggle that edge and its tree path. Conversely every spent-lie possibility on a truthful prefix is of this form, since its queried difference has exactly one read-once edge and the boundary must vanish. Consequently there is at most one such edge (the truthful possibility reserves three of the four transcripts). Every edge between components has been read at least once; every other internal edge outside the tree has been read at least twice. For component sizes s_i this requires at least
```
E + Σ_i [binom(s_i,2)−2(s_i−1)] − 1
```
probes. The bracket is −1 at sizes two and three, zero at sizes one and four, and positive above four. To reach K−1, there must be m saving components and one read-once internal chord. With 2m+1 vertices this leaves **one three-vertex path and m−1 disjoint pairs** in U. The other possible partition, m pairs and a singleton, has no internal chord. Equality also forces every queried edge to have been read only once.

## A fixed prefix of K−2 is impossible

One step earlier, after K−2 truthful probes, restore the last removed edge g to the unqueried graph just described. Write P for its three-vertex component. There are three cases:

1. If g connects P to a pair, flip the answer to g at that next step on the truthful path. At that stage one obtains six candidates with their lie spent, indexed by the six links between P and the pair, too many for the last two bits. Hence such a g is impossible on a truthful path, even adaptively.
2. If g is the chord within P, the K−2 unqueried graph has a triangle and at least one pair. If this prefix is nonadaptive, flip one of the six observed links between the triangle and a pair. Each of those six candidate errors comes with two distinct undetectable toggles of the unqueried triangle. These twelve candidates have spent the lie and cannot fit in the last three bits.
3. If g connects two pairs, the unqueried graph at K−2 has the triple P and a separate four-vertex tree. In a nonadaptive prefix flip any observed link between them. There are twelve possible error links and thus at least twelve spent-lie candidates, again too many for three remaining bits.

The link count in each case is exact as a lower bound: relative to the reference graph, for an alternate observed link between the same two components, toggle the cycle made of the flipped link, the alternate link, and paths in the unqueried components. The alternate link is then the lone mistake. Use the reference for the flipped link itself. Different observed error links give distinct graphs, and cycles in unqueried components give independent additional toggles. In cases 2 and 3 we need a fixed prefix specifically to guarantee that the flipped answer does not change which later prefix edges were queried.

Thus a hypothetical odd-order K+1 strategy cannot be obtained by a fixed long read bank with only a short adaptive cleanup. It must use earlier branch information. The proof concerns recovery of the mixing graph, not of the physical even lifts.
