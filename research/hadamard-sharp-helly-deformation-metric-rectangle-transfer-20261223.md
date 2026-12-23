# Physical deformation metric of sharp Helly trees (pass 133)

Directory 000072: operational technology excluded. Independent extension of the [one-swap graph](https://github.com/eliottcassidy2000/math/commit/3d8d4a598e1f3527bfc534544822958605a761e8). Fix two symbols, one product block, k>=3. Swaps mean deletion+addition of an occupied mark (distance2). Let h_i=(d_i−1)/2.

## Named directions give an exact first threshold

If the chosen majority line changes in a set S of axes, a new line in dimension i∈S originally contained at most one occupied site, and must end with h_i+1. Thus at least h_i additions lie on it. The subfamily of new lines in S has an acyclic line-junction incidence graph after junctions of degree1 are removed. Total duplicate counting of additions across these lines is at most |S|−1. Therefore

    swaps >= sum_{i in S} h_i − (|S|−1).

This is a universal lower bound, even if the two words disagree in other marks. In particular a budget b<h_i freezes direction i.

For the first deformation scale, b=h_min, coprime distinct odd orders give h_second>h_min, so only smallest line can move. If it joins two or more components of the other lines, relocation is impossible while those lines stay physically fixed: their variable axes are disjoint across components, anchored on the old line, and their projections across the remaining coordinates cannot share a different anchor. If leaf, every new placement at an occupied core point costs exactly h_min private marks, and no core mark can change at that minimal cost. Thus the entire clique metagraph of pass132 generalizes to the first shape-changing budget h_min for any smallest odd order, with isolated nonleaf shapes (not just order3). For d_min>3 the one-swap graph is empty, but its first nontrivial scale is geometrically the same quotient.

## Exact rectangle move for any pair
The lower bound for two moved axes i,j is h_i+h_j−1, and it is attained for every pair as long as a connected core on the other axes exists. Choose any occupied core point X. In the i,j grid through X use coordinates so X=(1,0), O=(0,0), Y=(0,1), Z=(1,1). In the old support choose the i-line j=0 containing O and X, and j-line i=0 containing O and Y, with h_i+1 and h_j+1 occupied marks respectively, including named corners. Their union meets core only at X. In the new support use the i-line j=1 through Y and Z, and j-line i=1 through X and Z, same quotas. Their intersection is now Z rather than O; core still meets only X. The old/new supports retain exactly X,Y on these two-line patches; all other sites are on disjoint sides of the coordinate rectangle. Both patches contain h_i+h_j+1 sites. Exactly h_i+h_j−1 swaps, changing both majority lines and transferring the core attachment from the i-line to the j-line.

This works even if h_i or h_j=1. No core marks are touched, and the two-coordinate rectangle is a literal transfer operation. For d=3,5 its cost is2, for 5,7 cost4, for 7,11 cost7. If signs or weights cannot be changed freely inside the rectangle, one must retain the physical guard rather than invoke this abstract move.

## Three archive roots
- [Antipodal CRT blind trades](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md): changing several axes can save shared corners but requires actual support tracking.
- [Collatz exit-anchored budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-primitive-itinerary-exit-anchored-rotation-budget.md): separate first admissible movement from later readout.
- [Convex pinwheel seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md): fixed core with two exchanged axes.

Gauss's minimum counterexample core overlap likewise forces named outgoing valences; here the seam literally switches the direction with the core while never reducing the number of occupied points. The pair bound is exact; the larger-set bound is a lower bound, not asserted attainable for every S.
