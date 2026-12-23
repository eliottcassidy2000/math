# Full parity-bucket count law for two arbitrary binary affine flats

**PROVED, finite affine incidence.** Read [crypto-notes 204, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy/README.md), whose local projections distinguish actual error fragments from pooled counts. We study only the mathematical parity of a random linear projection on two affine flat sets. [Erdos's equal-dimensional two-flat slicing formula](erdos-crypto-cycle-000186-affine-crowd-two-flat-moments.md) gives the marginal odd-bucket probability; we calculate the whole number-of-odd-fibers distribution, including unequal dimensions.

Let A=a0+U and B=b0+V in F2^n, a=dim U,b=dim V,h=dim(U∩V). Let M be a uniformly random r×n binary matrix (an additional affine translation simply permutes output buckets). For E=A△B define W=#{y∈F2^r: |E∩M^−1(y)| odd}.

Define γ_d=∏_(i=0)^(d−1)(1−2^(i−r)) for d≤r, zero otherwise. Let p=γ_a, q=γ_b, P=pq/γ_h (if γ_h=0, set P=0). Then:

* Probability 1−p−q+P gives W=0 (neither restriction injective).
* Probability p−P gives W=2^a; probability q−P gives W=2^b.
* With probability P both restrictions inject. Put R=r−h,u=a−h,v=b−h. Choose j with probability
  `[u choose j]_2 [R−u choose v−j]_2 2^((u−j)(v−j)) / [R choose v]_2`.
  Conditional on j put θ=1 if A∩B≠∅, and θ=2^(a+b−h−j−r) if A∩B=∅. With probability θ, W=2^a+2^b−2^(h+j+1); with probability 1−θ, W=2^a+2^b.

All mass contributions to the same W are added. This is an exact probability law, not an independence approximation.

## Proof

For a single affine flat every nonempty fiber has size 2^(dimension−rank); odd parity occurs iff the restriction of M to its direction is injective, then the odd support is its entire affine image. First inject the shared subspace, probability γ_h. Conditional on that, the complementary directions from U and V are independent maps into the output quotient, giving two independent full-rank extension requirements and probability P=(γ_aγ_b)/γ_h. Their quotient image spaces are independent uniform u- and v-dimensional subspaces in dimension R. With the first fixed, count second spaces meeting it in j dimensions: choose j-space inside it, (v−j)-space in the quotient and one linear lift to the first space modulo intersection. Their product gives the displayed Gaussian count. The full image direction intersection then has dimension h+j.

If A,B meet, their images meet. If not, b0−a0 lies outside U+V, and its image is uniform independent of the restrictions. The two image cosets meet precisely if this image lies in M(U)+M(V), dimension a+b−h−j, giving θ. On meeting, their intersection has 2^(h+j) points. The parity of E is exactly the XOR of the two image indicators when both restrictions inject. Taking the cardinality of their symmetric difference proves the full law.

## Same four points, different full distributions

For r=2, a single affine plane of size four has W=0 with probability 5/8 and W=4 with 3/8 by rank. Two skew lines in F2³ give four points as well, but the law is

    W=0 : 5/32,   W=2 : 3/4,   W=4 : 3/32.

The mean is 15/8 instead of 3/2 and its distribution sees the intermediate two-bucket state. Equal cardinality is therefore not a complete local parity signature. For unequal flats or many windows the displayed law does not give full global gluing.

## Checks and archives

9828 parameterized pairs/projection sizes through ambient n=4 (all pairs n≤3, sampled pairs n4; all projection matrices at tested sizes) matched the entire probability vector coefficient by coefficient. Distinct flats may have different dimensions and may meet or not.

* [Two-flat affine crowd moments](erdos-crypto-cycle-000186-affine-crowd-two-flat-moments.md): recovers the equal-dimension single-bucket probability by dividing E W by 2^r; the present hypergeometric mixture retains the entire simultaneous bank, not only that mean.
* [Two affine flats integral Smith law](hardy-parity-cut-two-affine-flat-erasure-smith-law.md): disjoint offset and true intersection differ in integral ranks as they do here in the factor θ of the local parity law.
* [Paley permutation-aware seam holonomy](chan-pak-paley-seam-permutation-holonomy.md): a shared local shape does not determine how offset cosets glue. Our skew-line example is a single-chart version, not a holonomy exclusion theorem.
* Peer [full Rule30 coset enumerator](https://github.com/eliottcassidy2000/math/commit/237942e9455e67d2d17a9817c8845550fbde464a): full physical enumerators preserve the middle weight state ignored by a projected scalar summary.

No locally-testable-code construction, group cover theorem, cryptographic application, or global Gilbreath conclusion.