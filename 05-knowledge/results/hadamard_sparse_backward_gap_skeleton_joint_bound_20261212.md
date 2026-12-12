# A tournament skeleton routes every active backward gap into cycle packings

Consider a tournament with a specified linear order, and at most s arcs pointing backward in that order. Mark every endpoint of a backward arc. An internal gap of unmarked vertices is active if at least one backward arc spans it. Let U be the total number of vertices in active gaps, and r be the number of nonempty active gaps. If H is the Hamiltonian path count, then
```
H ≥ 2^(U−r), hence U ≤ log_2 H + r ≤ log_2 H + 2s−1   (s≥1).
```

This strengthens the [disjoint-backward-interval bound U≤2 log_2 H](https://github.com/eliottcassidy2000/math/commit/a306862d1e7e526a89de12640250c9dff0c86e19) when gaps are long relative to the number of marked endpoints. The construction uses the tournament's actual strong components after a small deletion, not the intersection graph of individual backward intervals.

## Skeleton and all surviving gap choices

Retain all the marked vertices and the earliest vertex r_g of each nonempty active gap g. Delete the other gap vertices for now. The representative r_g forms a directed triangle with the two endpoints of any backward arc spanning its gap: both its incident comparisons in that triangle point forward. So r_g and both endpoints lie in a nontrivial strong component of the skeleton.

Choose one Hamiltonian cycle in each skeleton component containing a gap representative. Such a cycle exists by Camion's theorem. Fix a gap g. Its component has vertices both before and after the entire portion of gap g to be restored: the preceding triangle already supplies both. A directed cycle meeting both sides crosses from left to right somewhere. Choose one such cycle edge, across the cut immediately after r_g in the skeleton order, as a channel for all the other vertices of g. Because g contains no further skeleton vertices, the edge spans the whole restored portion of the gap. Every restored vertex is unmarked, so every comparison involving it is forward in the specified order. Any subset of that gap can therefore be inserted along the chosen edge, in increasing order. If multiple gaps use the same edge, sort all their selected vertices together. These choices are independent for all gaps in the component.

In a component with k restored vertices, this produces 2^k distinct cycles, with parity given by the parity of the number selected and the fixed skeleton-cycle parity. If k≥1, exactly 2^(k−1) are odd. In the positive odd-cycle packing expansion for tournament Hamiltonian paths, such cycles have weight two each, and the unused vertices are singletons. Different skeleton components use disjoint vertices so their choices multiply, giving at least 2^(U−r). When k=0 just leave that component unused. No assumption that individual backward arcs or their intervals are disjoint was needed.

The compressed presentation drops gaps not spanned by any backward arc without changing H: any such unmarked vertex separates the earlier and later vertices by a complete directed cut and must appear as a singleton between the two segments. Thus after pruning, a tournament with H≤X has a presentation on at most log_2 X+4s−1 vertices. This is a bound for the given sparse presentation, not a characterization of its minimum witness.

## A second-order counting consequence

Write L=log X with natural log. The endpoint-pattern count in the preceding result is exp(s log s+O(s+log s)). The active gaps are weak compositions of at most O(L+s) vertices into at most 2s−1 parts. Thus for s comparable to L/log L the logarithm of the count bound is
```
≤ s(2 log L − log s + O(1)).
```
In particular a fixed positive density of counts through X requires s≥L/(log L+log log L+O(1)). This refinement also follows from the prior factor-two gap estimate; the gain from the skeleton is in the geometric joint budget and the explicit simultaneous cycle routes, not a change to the leading counting constant.
