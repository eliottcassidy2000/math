# Exact diameter when the incoming port count is fixed

Keep a progression packing fixed inside one majority cycle of the [named reserve](./tournament-31-mixed-majority-cycle-decoder.md). Its uncovered gaps are paths, and a state is any matching on those paths; unmatched vertices are the incoming ports. This is local: the other two cycles have not been asked to supply these ports.

If there are h hole vertices and both states must have p incoming ports, put k=(h−p)/2. Let C be the maximum matching capacity over all gaps, and d=C−k. List the capacities of **even-size gaps only** in increasing order, m₁≤...≤m_e. The exact largest number of outgoing mixed triangles replaced is
```
D(k) = k − Σ_(i=1)^max(0,e−2d) m_i,    0≤k≤C.
```
As usual, no state exists if k is nonintegral or outside [0,C]. At maximum matching size all even gaps are frozen. Each unit of shared slack frees at most two of them, and it is best to free the largest capacities first. This extends [Euler's prescribed-port single transport](./tournament-31-fixed-gap-prescribed-port-single-transport.md) to arbitrary simultaneous changes, and refines the [unrestricted common-count diameter](./tournament-31-fixed-barrier-exact-local-diameter.md).

## Proof

A path of v vertices has two edge-parity banks of sizes ceil((v−1)/2) and floor((v−1)/2). Both are matchings. On an odd-size gap, for any legal sizes a,b the two matchings can therefore be chosen disjoint. On an even-size gap of capacity m, the two sizes can again be chosen disjoint unless a=b=m: put the full matching, if any, in the larger bank. If a=b=m on an even-size path, the perfect matching is unique and all m edges are common.

For two matchings with k edges each, count d missing edges from maximum in each matching separately. To avoid a frozen even gap, at least one of the two matchings must spend at least one unit of slack there. Thus at least e−2d even gaps, if this is positive, are frozen. Their common edge cost is at least the sum of the smallest such capacities. This proves the upper bound.

For equality when e≥2d, take the 2d largest even gaps, spend one slack in the first matching on d and one in the other on the remaining d. All other gaps are full. Select opposite banks as described above on every gap not frozen. This spends exactly the two slack budgets and incurs precisely the asserted overlap. When e<2d, distribute the e even gaps between the two matchings with at most d assigned to each. Start with one unit of slack on each assigned gap, then spend each remaining budget anywhere that still has capacity. This cannot refreeze any gap. Select opposite banks on all gaps, giving zero overlap and the stated k. In both cases the unmatched vertices define valid local incoming ports.

The maximization over k recovers floor((h−g)/2) for g nonempty gaps. Indeed h−g=2C−e, and taking d=ceil(e/2) achieves C−ceil(e/2) with no overlap; the general bound comes from the available edges in the gaps.

## Two concrete checks

- Gaps of lengths 2,4,6 and 5 have capacities (1,2,3,2). At k=8, all even gaps freeze and the diameter is 2. At k=7, the even capacities 3 and 2 unfroze and the sole compulsory overlap is 1, giving diameter 6. At k=6 all can avoid overlap and the diameter remains 6. This matches the unrestricted floor((17−4)/2)=6.
- In the [explicit length-15 named witness](./tournament-31-long-clock-gap-and-batch-transport-cutoff.md), the other eleven gaps all have size one; there are no even gaps. With twelve incoming ports, k=7 and the exact diameter is 7. With ten incoming ports, k=8 exceeds capacity and the witness cannot be used. The distinction matters for the remaining 137-profile placements.

This exchange proof resembles the archive's [ownership-based fault budget](https://github.com/eliottcassidy2000/math/commit/c9e8eef19c0b69e294add998edb8cd97017ea031) in that each freed component must receive its own budget unit. It differs from the [generalized erasure-packing bound](https://github.com/eliottcassidy2000/math/commit/13515e72bc7261e823658e2153dde54b0267b6c8), where overlapping supports change the count. Here barriers make the component prices exactly additive until the two common-cardinality constraints couple their budgets.
