# The packed height sweep transports its dual certificate

[The original-vertex sweep](https://github.com/eliottcassidy2000/math/blob/0c9b2c46fa4bb64c85af93a3c11ce4898f77f3f6/research/shannon-bsd-packed-height-sweep-one-cut-per-prefix-increment.md) finds the next exact height by one cut. [The circulation theorem](https://github.com/eliottcassidy2000/math/blob/fab5dbefa6b000746696259f39a98bec0da58f77/research/shannon-bsd-packed-convex-tension-circulation-certificate.md) certifies a fixed height. These tasks can use **the same flow**: at the next height no dual feasibility solve is needed, and the cut capacities are directly the uncancelled discrete slopes.

Let each forward edge e=(i,j) have convex integer-tension cost phi_e with permitted interval [l_e,r_e]. Let U be the coordinatewise least optimum at terminal height k, d_e=U_j-U_i. Write a_e=phi_e(d_e)-phi_e(d_e-1) and b_e=phi_e(d_e+1)-phi_e(d_e), with -infinity or +infinity at the appropriate feasibility boundary. Assume a supporting signed flow f_e in [a_e,b_e], balanced at interior vertices, with net inflow lambda at n. This lambda is also the flow value from 0 to n. Define two nonnegative residual capacities
```
 i -> j : b_e-f_e,
 j -> i : f_e-a_e.
```
Let g be an ordinary maximum 0-to-n flow in this residual network and gamma its value. From a minimum cut let delta=0 on the source side and 1 on the sink side. Choose the *least* sink side, equivalently vertices that can reach n in the residual graph after max flow. Then U+delta is the least optimum at height k+1, the energy increment is **lambda+gamma**, and f plus the signed net augmentation of g is a supporting flow for this new optimizer. Its value has become exactly the last switching price.

Proof: by interlacing it suffices to test binary delta on the prefix vertices with delta_0=0, delta_n=1. For each edge let eta=delta_j-delta_i. At eta=1 subtracting the existing dual price leaves b_e-f_e; at eta=-1 it leaves f_e-a_e. The inherited prices telescope to lambda by interior flow balance. Thus total increment is lambda plus ordinary cut capacity; missing adjacent tensions have infinite cost. If k+1 is feasible, a finite cut exists. Across a minimizing cut the corresponding residual arcs out of the source side are saturated and no flow crosses back. On an edge increasing its tension, this forces f'_e=b_e, which is exactly the new left slope; on a decreasing edge f'_e=a_e, exactly the new right slope. Unchanged edges merely receive an in-range adjustment. So f' is a supporting flow at U+delta. Max flow changes its value by gamma. This proves both certificates together, and also gives convex switching prices directly from gamma>=0.

For unconstrained spine words the initial U=0 has an explicit support, even with arbitrary fields: assign the finite forward slope at zero to each nonspine edge. Across each consecutive prefix cut, choose the spine flow to make total crossing flow lambda. If lambda is the minimum of the sums of these assigned nonspine crossings plus the indicated spine forward slope, all spine supports are valid. For pinned models start at the least feasible height with any supporting flow, then update as above. General initial supporting flow existence follows from the circulation theorem. The algorithm retains the same comparison graph, not necessarily the identical capacities: slope intervals are updated on edges whose tensions change.

Independent replay compared every step against full enumeration in **2,275** cases with signed integer convex costs. Residual flows were also checked against the next slope intervals. Note the min-cut tie convention: reachable from 0 gives the *greatest* sink-side shift; the least shift uses vertices that can reach n instead.

## Archive cross-links

* [Prime-ending circulation](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) makes the inherited price telescope on the same labeled edges.
* [Collatz phase occupancy](https://github.com/eliottcassidy2000/math/blob/604c11b73d28112807ad6ab3aef3de6d306fcb3d/research/collatz-rotating-cut-farey-phase-slip-occupancy.md) separates compulsory full motion from excess routed on named arcs.
* [The Gilbreath staircase](https://github.com/eliottcassidy2000/math/blob/100084fa7761d8470f0c0590d9419034895c5c9e/research/gilbreath-robust-multiple-append-staircase-certificate.md) likewise carries an existing local certificate forward and charges the new residual. Its parity recurrence is not identified with this convex flow.

This is an exact optimization certificate in the ordinary packed model, not a construction of the mixed BSD endpoint.
