# Two exact algorithms for circular gluing of overlapping radius intervals

[Euler's signed-cut formula](./project-zeros-overlapping-circular-intervals-signed-cut.md) reduces the free common coupling of symmetric two-radius charts to a signed graph with edge difference Δ_ij=4(w_iw_j−L|I_i∩I_j|), L=2R. Here the interval geometry permits exact dynamic programs in two different regimes. With integer endpoint coordinates, let W=Σ_i w_i, n the number of charts, and d the maximum number of interval interiors covering one point. The following algorithms produce an optimal deterministic assignment, and hence the attaining four-row joint coupling.

* Arbitrary overlaps: O(n·2^d·(W+1)) by sweeping the radius axis.
* A laminar family (intervals nested or disjoint): O(n²(W+1)²), **even at unbounded nesting depth**.

These are pseudopolynomial in endpoint widths; rational inputs may first be scaled by a common denominator. Disjoint intervals already include weighted partition, so the width dependence is meaningful. These algorithms concern the free model, not a replacement for any prescribed Project Zeros comparison.

## The correct sign of the variance objective

Let f(x)=Σ_i s_i 1_(I_i)(x) for s_i=±1, on the full window of length L. Put b=∫f=Σ_i w_i s_i and I=∫f². The cost as a function of the assignment has variable part
     
    (1/2) Σ_(i<j) Δ_ij s_i s_j = b²−L I + constant.

Thus minimizing the gluing cost **maximizes** the squared norm of the *centered* signed interval profile, not minimizes it. Equivalently, at each fixed b the optimization must maximize I. The sign is also checked by the disjoint case, where I=W is fixed and the optimum becomes balanced partition. Pairwise preferred equal bits on substantially overlapping intervals correspond to positive inner products of centered indicators, hence have the correct attractive sign under maximization.

## Sweep for bounded overlap

Sort the endpoints. For each state consisting of the sign bits of the currently active intervals and the running b of all intervals already started, store the largest attained I up to the current endpoint. Between two consecutive endpoints with gap ℓ, add ℓ times the square of the sum of the active bits. At a start, branch on s_i and add w_i s_i to the running b; at an end forget the bit and merge states by maximum. When several endpoints coincide, process endings before starts; there is no integration cost at one point, and this realizes the stated interior overlap parameter. The update is exact because all past dependencies relevant to future integration are in the active signs, and if states agree in those signs and b, smaller past I can never win. At the end compare L I−b² over b. Integer b lies in [−W,W], and a bit mask plus a cached signed count gives O(n 2^d (W+1)) updates. Backtracking gives the assignment, or merging states alone gives the optimized value.

## Laminar recursion independent of overlap depth

In a laminar forest each interval i has disjoint maximal proper children. Equal intervals, if any, may be arranged as a chain with zero exclusive width until the last copy. Write ℓ_i=w_i−Σ_children w_child. Let F_i(a,b) be the largest contribution to I on interval i from the whole subtree, given signed coverage a from strict ancestors and subtree signed width b. With t_i=±1 the chosen bit, the recurrence is

    F_i(a,b) =
      max [ ℓ_i (a+t_i)^2 + Σ_child F_child(a+t_i,b_child) ],
      over t_i=±1 and w_i t_i+Σ b_child=b.

The exclusive part sees exactly a+t_i, and the rest is a disjoint union of child intervals. Integer convolution by maximum computes the child combination in O((W+1)²) per child and per admissible ancestor sum a∈[−n,n]. Unattainable signed widths carry value −∞. Combine the top roots at a=0 in the same way, then maximize L I−b². This proves the given bound and is exact at arbitrary nesting depth.

The [disjoint weighted partition example](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md) is the base case \`no overlap\`; the [short-lane error decoder](./gilbreath-shifted-odd-reserve-multiple-wrong-comparisons.md) is a distinct low-memory sweep using a finite active phase; and the [shared least-prime residue test](./chord-collatz-single-mark-density-gcd-component-formula.md) reduces a different gluing question to connected components. None of these algorithms manufactures an arithmetic choice of the coupling.
