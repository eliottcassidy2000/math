# Where the optimal Pascal deficit forces the individual support sizes

The [all-width cutoff](https://github.com/eliottcassidy2000/math/blob/952e14f9cc8c269e71b7b191f70ed16eeb0720b8/research/gilbreath-pascal-apex-exact-deficit-all-prefix-widths.md) fixes the optimal sum of the unpunctured coefficient and output weights C,V. It does not fix their partition. There are nevertheless entire bands where the **unordered** support pair is forced, even without equality in the product bound. Work over any field. Set r=floor(log₂ n), Q=2^ceil(r/2), M=ceil(n/Q), and s=QM−n, so 0≤s<Q. Assume C+V=Q+M.

* If r is odd, the pair is {Q+x,M−x} for some x≥0, and necessarily **s≥x(Q−M+x)**. In particular s≤Q−M forces {Q,M}.
* If r is even, set k=M−Q. The pair must be {Q+x,Q+y} with x,y≥0 and x+y=k. It necessarily satisfies **s≥Q min(x,y)−xy**. In particular s≤Q−k forces {Q,M}.

For example width 91 has Q=8, M=12 and s=5; splitting as (9,11) is no longer ruled out by this test. At every width 92–96 the optimal pair is forced to be (8,12) up to swap. This includes widths 92–95 where their product is strictly bigger than n. The inequalities only restrict candidate pairs and do not assert attainability of other pairs.

## Proof

We may exchange C and V even over an odd-characteristic field. If P is subset zeta and D multiplies a coordinate I by (−1)^|I|, then PDP=D on a downset, by binomial cancellation inside each Boolean interval. Thus DP sends an apex-one polynomial to another apex-one polynomial, exchanging the two weights.

If r is odd, h=2^r=Q²/2. If C<Q, the full lower cube needs at least h/(Q/2)=Q outputs by the [full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md). Hence at least one member of the pair is ≥Q; since M≤Q, write the pair as stated. Use the product inequality n≤CV=QM−x(Q−M+x).

If r is even, h=Q² and 0≤k≤Q. Were C<Q, the full lower cube would force V≥2Q, hence C≤k. For k<Q, the product is at most 2Qk since C(Q+M−C) increases up to k, contradicting s<Q and n>QM−Q≥2Qk. For k=Q and C<Q, the product is at most (Q−1)(2Q+1)=QM−Q−1, also impossible. By the signed inverse argument neither weight is below Q.

Now write C=Q+x, V=Q+y. If x or y is zero the stated bound is automatic. Otherwise C<2Q and the full lower cube supplies U≥Q of the V outputs; the upper output weight is at most y. If the constant in its upper polynomial does not cancel, the upper product bound gives n−Q²≤C y=(Q+x)y. If it cancels, the upper *coefficient slice* itself has nonzero constant, at most x coefficients (the lower slice has at least Q by its staircase, since V<2Q), and at most V outputs because its transform is the difference of the upper output and the restricted lower output. Thus n−Q²≤x(Q+y) in that case. Subtracting either bound from the quota Qk gives s≥min(x(Q−y), y(Q−x)) as claimed. For x,y positive and x+y=k, this minimum is at least Q−k+1.

This is an individual-budget exclusion for the local contact code, not a statement on actual prime collars or an odd-prime signed comparison. The archive moves are the marked apex, reversible rather than exact-equality sign bookkeeping, and retaining the upper threshold after projecting to the optimal sum.
