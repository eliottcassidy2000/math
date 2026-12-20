# The packed-anchor MaxCut becomes an exact min-cut in cumulative coordinates

This completes the optimization side of [Parmenides's equal-displacement-mass interval decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/23c8afb6904d7cb11079f2d8e68de0d88390d39a/abstract-concepts/bsd-irregular-packed-cut-equal-displacement-mass.md) and [the packed-anchor cut interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md). It removes the zero/small-field limitation. The model remains finite ordinary log-Vandermonde packing, not the BSD endpoint transfer.

Suppose the nonconstant spin score is
[
 E(s)=\sum_i h_i s_i+\frac12\sum_{a<b} c_{ab}\Big(\sum_{i=a}^b s_i\Big)^2,\qquad s_i\in\{-1,1\},
]
with every c_ab>=0 and arbitrary signed fields h_i. In particular the condition holds for equal displacement mass on ordered disjoint swept supports. (A factor of four between high/low and spin coordinates is immaterial; use consistent score units.)

**Theorem.** The exact global minimum with arbitrary fields is an ordinary s-t min-cut in an extended network having O(n²) vertices and O(n⁴) edges. The same is true with a prescribed number of high blocks, or with any named block orientations fixed. This is not a sign gauge on the original complete MaxCut graph: it uses prefix counts to preserve the relational squares.

## Cumulative lift and threshold implication graph

Put U_0=0 and U_i=(i+sum_(j<=i) s_j)/2. This is an integer nondecreasing path with U_i-U_(i-1) in {0,1}, 0<=U_i<=i. Each interval cost becomes
[
 \frac{c_{ab}}2[2(U_b-U_{a-1})-(b-a+1)]^2,
]
and the fields become linear differences 2h_i(U_i-U_(i-1))-h_i. The interval potential is convex in the difference, so its mixed unit difference in the two arguments is exactly -4c_ab<=0. In these coordinates the same interaction that was a positive spin coupling has become a submodular pair cost.

Represent U_i by ordered threshold bits z_(i,k)=1[U_i>=k], 1<=k<=i. Directed infinite-capacity arcs encode
    z_(i,k+1) -> z_(i,k),
    z_(i-1,k) -> z_(i,k),
    z_(i,k+1) -> z_(i-1,k).
These are necessary and sufficient for the threshold bits to represent one valid cumulative path. A known final occupancy fixes the threshold bits of U_n. A fixed individual spin is an equality U_i=U_(i-1) or U_i=U_(i-1)+1, encoded by adding the reverse implications on the relevant monotonicity bounds, with fixed zero/one boundaries as necessary.

For an interval potential F(x,y), discrete double telescoping expresses F(U_i,U_j) as F(0,0), linear threshold terms, and
    sum_(k,l) [F(k,l)-F(k-1,l)-F(k,l-1)+F(k-1,l-1)] z_(i,k)z_(j,l).
Every coefficient is -4c_ab. The term -w z z' equals (w/2)|z-z'|-(w/2)(z+z'), realized by an undirected finite cut edge and two unary adjustments. Signed unary terms are implemented by source or sink edges with a constant shift. Choose an infinite-arc substitute larger than the sum of finite capacities if desired. Therefore feasible cuts correspond exactly to all original spin words and their cut weights differ by one global constant from E(s). Minimum cut is exact. All source/sink unary adjustments and edge capacities are computed from the named c_ab and h_i, not from any truncation. Standard max-flow algorithms take polynomially many arithmetic/comparison operations; when weights are irrational logs, this statement uses exact real comparisons (or certified sufficient precision), not a separate bit-complexity claim.

There are sum_i i = O(n²) threshold vertices. For each of O(n²) intervals at most O(n²) threshold pairs are linked. This gives O(n⁴) edges before compression. Strict equality of all masses is not needed if the actual coefficient bank already has c_ab>=0. Contrast with the original three-block positive-coupling triangle, which cannot be made a submodular binary pair model by independently reversing signs; extending the register genuinely changes the feasibility geometry.

Example: for a fixed count k, the global optimum need not alternate, and arbitrary fields can favor a completely unbalanced word. The network imposes that count exactly. In the homogeneous zero-field case it recovers the known alternating optima. The companion's interval-square decomposition proves why those optima are simultaneously minimal on all intervals; the cut representation handles the rest of the field range.

## Exact first-defect margin under equal packed mass

[Lagrange's first-defect classification](https://github.com/eliottcassidy2000/math/blob/f58c79ac79029d37dbcd1f3673b2426fd48782bc/research/lagrange-bsd-multi-anchor-first-defect-six-per-block.md) says the best nonfully packed configuration has one defective interval, one of six named patterns, with all other intervals packed. Fix that interval's actual points. The remaining packed blocks retain their original swept measures and equal mass; removing one index does not invalidate the ordered interval argument. Their interactions with the fixed defective block enter only as unary fields. Hence each proposed defect is solved exactly by the same extended min-cut. At most 6n such networks plus the packed one suffice to compute the exact first-defect margin globally, without enumerating 2^n corner choices. This assumes the first-defect theorem's hypotheses (fixed occupancies and pins). It does not assert that a reweighted score still obeys the six-pattern reduction; rather it gives the genuine all-prime margin to which a separate perturbation bound can be applied.

## Replay

I compared the construction against exhaustive enumeration of all spin words on n=2,...,8, 30 deterministic random banks per n. Banks used nonnegative integer c_ab on arbitrary intervals and signed integer fields. All 1,470 fixed-cardinality minima matched, as did every unrestricted minimum. (For the replay scale, use E=sum c*(interval spin sum)^2+sum h_i s_i, giving mixed threshold coefficient -8c instead of -4c.) The finite check includes fields well beyond the alternating regime and interval banks not translation invariant.

Three historical connections:
* [Erdos #592 shift-graph MaxCut](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/gauss_erdos592_shift_graph_exact_maxcut_odd_inversion_defect_20261212.md) gives an exact reduction to a cut score; here the prefix lift makes a special convex interval interaction tractable by minimum cut.
* [Many apex binary rim charges](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/graphic-charge-many-apex-rim-binary-sharp.md) keeps interval sums instead of local binary reports. The U_i path is the minimal cumulative register for all those sums.
* [Greedy, two-chart flow, three-chart matching](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md) explains how a common-witness geometry can be tractable after an appropriate enlargement. Here convex interval structure is the extra ingredient, not a generic MaxCut algorithm.
