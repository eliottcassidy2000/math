# Calibrated references: sharp small-rounding constant, including parity

This sharpens the [projected-anchor certificate](https://github.com/eliottcassidy2000/math/blob/d7a13e7204c72c18074b7f939f914033ad7e9480/research/cauchy-rounded-clock-calibrated-anchor-mixed-faults.md) at the minimum read budget N=2t+e+2. On a physical circle of circumference 2a, query one unknown mark at each of N known distinct anchors. Honest reads have absolute error at most ε for F(d)=cosh(a)−cosh(a−d), t may be arbitrary lies and e may be flagged erasures. For a nonantipodal bank write d_min,d_max for its smallest and largest pair distances, and put
```
g = min(d_min/2, a−d_max).
```
The exact leading worst-case minimax position error as ε→0 is
```
ε/sinh(g) + o(ε).
```
It depends on the *physical lifts* of the projected anchors, so it is not generally the projected spacing certificate.

## Two surviving reads fix the constant

For a fixed pair of anchors with shorter separation d<a, let two candidate unknowns approach one another at separation s. The least possible leading value of the maximum discrepancy on this pair, divided by s, is sinh(min(d/2,a−d)).

To prove it, take a convergent subsequence of their short-arc midpoint m. If it limits to neither anchor, the two limiting absolute slopes are sinh(a−d(m,u_i)); this includes the zero derivative at an antipode. The larger is at least sinh(d/2), because the distance from the antipode of m to at least one anchor is ≥d/2. Equality is attained by taking m antipodal to the short-arc midpoint of the anchor pair. If the limiting m is one anchor, the other gives slope sinh(a−d). The first anchor can have exact discrepancy zero by centering there. Compactness proves the lower bound uniformly, and these two explicit midpoints give the upper bound.

Any two feasible unknowns must agree to within 2ε at at least two anchors, after dropping the erased sites and both lie sets. Conversely if two candidate sites agree within 2ε at some pair, supply midpoint reports on that pair. Allocate the remaining 2t+e anchors across the erasure budget and two disjoint t-sets, reporting one of the exact candidate values at each unerased anchor. The two sites then fit the same transcript. Compactness and exact distinguishability at ε=0 make all feasible sets lie in a short arc when ε is small. Half their diameter is both the optimal radius of such an arc and a lower bound against an ambiguous pair. Taking the least two-anchor slope over all pairs proves the formula. If an antipodal pair exists the same ambiguity construction works even at ε=0.

## Exact optimal layout at N reads

At odd N the optimum is g=a/N, attained uniquely up to isometry by the regular N-gon. The minimum physical spacing is at most 2a/N by averaging, and the odd regular N-gon has largest shorter distance a−a/N.

At even N the optimum is g=a/(N+1), attained precisely by deleting one vertex of a regular (N+1)-gon. Indeed all physical consecutive gaps must be at least 2g. Any block of N/2 consecutive gaps then has length between Ng and 2a−Ng. If g>a/(N+1), its two marks are closer to being antipodal than the allowed distance g. At equality the two possible half-block lengths are exactly a−g and a+g. Subtract 2g from every gap: all surplus sums to 2g, and each half-block contains either the entire surplus or none. If two distinct gaps carried positive surplus, some half-block would contain just one of them, impossible. Thus one gap is 4g and the rest 2g. This is the deleted vertex configuration, which indeed has d_min=2g and d_max≤a−g.

This improves the min-read design constant in a calibrated finite comparison model. It does not address how to learn the reference positions or the physical circle itself.
