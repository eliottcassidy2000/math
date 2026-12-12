# Planted clique blocks obstruct a faster spectral-core tradeoff

The guard spectral-core bound O(Delta^(1/3)) in both deletion fraction and relative operator error leaves open how far either quantity can be improved. The following construction rules out a simultaneous exponent >1/2, even if centering is allowed to have growing rank. Unlike adding a disconnected clique on fresh labels, it spends only the product of affected fraction and planted eigenvalue, because the old pentagons on those labels can stay.

Start with the projective orthogonal polarity anchor graph on n=q^2+q+1 labels with a near-perfect guarded-pentagon packing, as in the sharp anchor-constant construction. Write A0 for its zero-diagonal adjacency and Delta0 for its slack parameter. Let r=sqrt(n-1). For fractions delta,t tending to zero choose s=floor(tq), M=floor(delta*n/s), and M disjoint s-label blocks. Assume M tends to infinity, t*sqrt(q) tends to infinity, and delta*t dominates Delta0. Complete each block to a clique. Drop just the old pentagons with a newly anchored *side*. Anchoring extra edges does not harm any of their diagonals. Since packed sides were disjoint, at most one old pentagon is lost per added anchor edge.

## Budget

For N=binom(n,2), E anchors and S packed sides, the identity is

    xi*n*r^2 = 2N + 2(r-2)E - 4S.

Adding at most M*s^2/2 anchors and losing at most five packed sides per edge gives Delta=O(Delta0+delta*t). In fact Delta=Theta(delta*t) in the displayed regime. To see this, let B be the polarity adjacency including loops. Distinct points have one common polar neighbor and the degrees including loops are q+1, hence B^2=qI+J and B1=(q+1)1. Thus A0=((q+1)/n)J+R with ||R||<=sqrt(q)+1. Every s-label block originally had at most ((q+1)s/n + sqrt(q)+1)s/2 edges, which is o(s^2) here. The budget identity then gives the lower bound as well.

## Spectral obstruction after deletion

Delete fewer than Ms/4 labels arbitrarily. At least M/2 blocks retain at least s/2 labels. On the span of their normalized clique indicators the planted full-clique adjacency has quadratic form at least s/2-1. The adjacency of originally present edges inside the planted blocks was double-counted by this description; remove it. This correction is block diagonal of norm at most sqrt(q)+1+(q+1)s/n by the same decomposition of A0. The original adjacency on the remaining vertices is a positive rank-one matrix plus a matrix of norm at most sqrt(q)+1. Therefore the new adjacency has quadratic form at least s/2-1-2(sqrt(q)+1)-(q+1)s/n on the entire span. In particular for large q this is at least s/3. Any centering matrix of rank less than the dimension of that span has a kernel vector there, so the centered operator norm is at least s/3.

Thus one cannot always delete o(delta*n) labels and obtain operator error o(t*r) together at slack Theta(delta*t). Taking delta=t tending to zero sufficiently slowly shows that both relative costs cannot be O(Delta^alpha) for any alpha>1/2. The exponent interval [1/3,1/2] remains, and no polarity rigidity is assumed for the general upper bound. This is an obstruction within the guarded-pentagon architecture, not an obstruction to untwisted tournament reconstruction by different means.
