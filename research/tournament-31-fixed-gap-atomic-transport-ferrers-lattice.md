# Atomic single-port transport is a product of Ferrers lattices

The [full batch distance histogram](./tournament-31-fixed-gap-full-batch-distance-transfer.md) measures how many old mixed triangles disappear between two fixed-port states, independent of the motion used to get there. A different exact quantity is the number of **atomic port hops**. An atomic hop replaces one matching edge by an adjoining edge sharing one path vertex. Its unmatched port moves two path vertices, and all other ports remain. Progression barriers never move.

## The graph, not just its distances

In a gap of v vertices write the k ordered matching-edge indices as e₁<...<e_k, using edges 1,...,v−1. The matching condition is e_(i+1)≥e_i+2. Thus the integers
```
a_i = e_i − (2i−1)
```
satisfy 0≤a₁≤...≤a_k≤v−2k. Reverse this list to obtain a partition in a k-by-(v−2k) rectangle. An atomic hop changes exactly one a_i by one, preserving these inequalities, and conversely each one-cell addition or removal is an atomic hop. This is a graph isomorphism to the cover graph of the Ferrers order-ideal lattice, not just an enumeration by binomial coefficients.

Consequently the connected components for a fixed total matching size K are exactly the profiles (k_i) of matching counts per gap, with Σk_i=K. In a component, the atomic distance between two states is
```
Σ_(gaps i) Σ_(edges j) |e_(i,j) − e'_(i,j)|.
```
The lower bound follows because one hop changes one coordinate by one. Attainment follows by removing the boxes outside the target ideal in reverse order, then adding the missing boxes in order. This keeps both the cap and the number of ports in each gap throughout. The diameter of a component is exactly Σ_i k_i(v_i−2k_i), attained between its empty and full Ferrers diagrams.

Even the number of shortest schedules is exact. In the disjoint union of the gap rectangles, let S be boxes present only initially and T boxes present only finally. No box of S and box of T can be comparable: in either direction the larger one's ideal would contain the smaller. Every shortest schedule therefore removes S in reverse order and adds T in forward order, with arbitrary interleaving. Its number is
```
binom(|S|+|T|,|S|) · LE(S) · LE(T),
```
where LE counts linear extensions of the indicated induced subposet. This counts actual atomic schedules, unlike counting endpoints with the four-state transfer.

## Largest component diameter under one quota

At total K, take the K largest entries, with multiplicity, from the marginal lists
```
v_i−2, v_i−6, v_i−10, …, v_i−4 floor(v_i/2)+2.
```
Their sum is the maximum atomic diameter over components. These are the successive increments of r(v_i−2r), decreasing by four. The top K can always be selected as prefixes of the lists, so this is both the greedy upper bound and an attainable component profile. It measures a different operation from the [fixed-K batch diameter](./tournament-31-prescribed-port-exact-fixed-gap-batch-diameter.md). A single matched edge in an eight-vertex gap can go from edge 1 to edge 7: it costs one simultaneous replacement, but six atomic hops, and moves a different unmatched port at each hop. A simultaneous repair can also change how many ports are in a gap; an atomic schedule never can.

This is the actual Ferrers partition walk hidden in the local [majority-pair cycles](./tournament-31-mixed-majority-cycle-decoder.md). It needs the ordered gap marks, rather than a global count. This note does not assert that the other two clocks can supply the port identities along any given schedule.
