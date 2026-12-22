# The full difference support of a Jordan rank tape contains a two-block interval witness

This gives the local certificate problem behind [Shannon's square-root adaptive rank reader](https://github.com/eliottcassidy2000/math/blob/87bbf730588af1346de750cd050f1ed4aaabcadf/research/shannon-a000568-adaptive-jordan-rank-square-root-reader.md) and Gauss's improved upper and lower constants (Slack message 1797918235.535979). It uses a valid partition promise and does not replace the separate arbitrary tuple hypergraph theorem.

For a specified partition lambda of n, write its multiplicity at positive length i as b_i. Let R(k)=sum_i b_i(i-k)_+ be its rank tape (R(0)=n and R(n)=0 are free). Make a family of closed intervals of internal integer rank sites:

* **Spread:** [i,j] whenever two distinct physical blocks have lengths i<=j. In particular [i,i] is present exactly when b_i>=2.
* **Contract:** [i+1,j-1] whenever lengths i,j are present and j-i>=2, allowing i=0 as a virtual zero block.

The family is finite. Every listed interval is the *exact* difference support of one other partition of n, with unit rank differences. Conversely **the difference support of every other partition contains at least one of these intervals**, measured with respect to lambda.

Consequently the minimum fixed bank certifying this particular partition against all rivals is exactly the interval stabbing number of this family, or equivalently the maximum number of pairwise disjoint such intervals. With t silent wrong scalar answers and e announced erasures, the target-specific fixed bank is exactly the minimum (2t+e+1)-fold stabbing bank, with distinct physical copies where available. It is a genuine reduction from all partitions of n to a polynomial-sized family of two-block transfers; it does not assert that an unknown partition can first be identified using its own optimal certificate.

## Elementary witnesses

Spread replaces (i,j) with (i-1,j+1), dropping a zero if necessary; R increases by one on [i,j] and is unchanged elsewhere. Contract replaces (i,j) with (i+1,j-1), inserting the virtual zero block as a real size-one block if i=0; R decreases by one on [i+1,j-1] and is unchanged elsewhere. Both preserve total dimension n.

## Completeness of the witness list

Let D=R_mu-R_lambda for any distinct partition mu. The discrete second difference at k is the change in multiplicity: Delta²D(k)=D(k-1)-2D(k)+D(k+1), and b_k+Delta²D(k)>=0, for 1<=k<=n (extend the rank tapes by zero past n).

If D has a positive component, choose a maximal contiguous run [l,r] on which D>0. Clip D to zero outside it and call the result E. At each interior coordinate in the run, replacing any negative exterior neighboring D by zero can only increase the second difference, and elsewhere Delta²E is nonnegative. Hence b+Delta²E is still nonnegative. On the run the sum of its second differences telescopes to -E(l)-E(r)<=-2. Therefore the run contains at least two physical blocks of lambda, counted with multiplicity. Choose their lengths i<=j: the spread interval [i,j] lies inside the run, so its entire support is inside the original difference support.

If no component is positive then D<=0. Choose any maximal negative run [l,r]. At each boundary l-1 and r+1, D is zero and at least one adjacent value is strictly negative. At each positive boundary index the corresponding multiplicity b must therefore be positive. When l=1, the left boundary is the virtual zero block. These two boundary lengths give the contract interval [l,r], contained in the difference support. This covers all cases.

## Exact certificate compiler

A fixed rank bank uniquely certifies lambda iff it intersects every witness interval: necessity follows from the elementary replacements and sufficiency by completeness. Counting physical copy names with multiplicities, the minimum Hamming distance from lambda's reports to all rival reports is exactly the minimum total bank weight in a witness interval. Unique correction on every transcript from lambda with at most t errors and e erasures is equivalent to this distance being >=2t+e+1 (two distinct codewords at smaller distance can be made ambiguous by erasing up to e differing names and splitting the rest into at most t changes on each side).

For arbitrary capacity of physical copies at each rank, run interval multistabbing greedy: process intervals by increasing right endpoint, add the rightmost unused available copy sites until the required quota of that interval is met. Standard exchange works because later intervals have at least as large a right endpoint. This gives the exact optimum or an infeasibility certificate. The ordinary nonrobust bank is the special case of quota one. Equivalently with free terminal sites 0,n, a gap between consecutive read ranks a,b is legal iff:

1. the total multiplicity at a<k<b is at most one;
2. for b-a>=2, the set of occupied lengths within [a,b], counting the virtual 0 if a=0, has diameter at most one.

A shortest path from 0 to n in the increasing DAG of legal gaps gives the minimum number of charged reads (edges minus one).

On an honest transcript an adaptive strategy tolerating t lies must hit each witness at least t+1 times, even though it need not query the whole rank tape. This is a target-specific lower bound, not a universal adaptive solution. In particular a randomized zero-error strategy must meet this certificate condition on every baseline path; an expected budget against oblivious faults is a different optimization.

## Finite checks and what the small thresholds mean

Exhaustively checked the support-containment assertion for every ordered pair of different partitions at n<=22: 4,507 total partitions and 2,621,834 ordered pairs. An independent legal-gap compiler through n=35 gave maximum minimum clean certificate thresholds 2,4,8,12,18,24,32 for budgets 1 through 7. These agree with Gauss's doubled-odd/even mass construction, which forces all ranks in a prefix individually and yields the all-order lower bound floor(sqrt(2n+1)-1). The finite census is not a proof of an all-order matching upper bound on the maximum certificate, and that quantity is not the adaptive minimax A(n).

Reproduce the support test by generating partitions, representing all elementary intervals by bitsets, and for each ordered pair forming the bitset of rank differences; test containment of at least one elementary interval of the first partition. The compiler checks the two displayed gap conditions directly, rather than enumerating all alternative partitions.

## Three archival transfers

- [Prouhet common boundary padding](https://github.com/eliottcassidy2000/math/commit/9a36d7cca90601dc586dfc1713cd0d851d63423c): preserving the interior trade leaves a finite set of boundary stencils to check. Here clipping a signed rank component is legal only because its discrete curvature remains nonnegative; boundary multiplicities are explicitly priced for negative components.
- [Sparse Fermat phase ruling saturation](https://github.com/eliottcassidy2000/math/commit/7df76d084aa51803acdb63f1391a9907a85e11f9): one missing unit coefficient detects the otherwise hidden ruling. Here every full rival contains a small named witness interval, so no separate high-order obstruction is needed for target certification.
- [Toothpick Hamilton graph-gradient distance](https://github.com/eliottcassidy2000/math/commit/85d1d3c9d759dd8044c7e1584ff7252b8d88a094): every nonconstant gradient difference contains a cut, and some cut is attained exactly. The Jordan theorem is its interval-support analogue: every nonzero rank difference contains an elementary transfer, and every elementary transfer is attained exactly.

No statement about arbitrary tournament isomorphism or elliptic rank is implied without a marked Jordan realization.
