# The dyadic carry clock separates row noise from row-to-row drift

The [carry count over the whole cone](https://github.com/eliottcassidy2000/abstract-structures/blob/d5ca7a7a2932f9cce61860382ed28976ee275a3d/abstract-concepts/gilbreath-carry-budget-half-precision-transition.md) has variance scale 3k/4 at depth 2^k−1. A reader staying in a single typical row sees a different variance. Fix a row index M with k low bits, and choose J uniformly from 0,…,M. For all but a vanishing proportion of the rows 0≤M<2^k, the number C of carries in J+(M−J) satisfies the conditional limit

    (C − [k−popcount(M)]) / sqrt(k/2)  ⇒  N(0,1).

Here “all but a vanishing proportion” means the conditional laws converge in probability over uniform rows. The same holds if a row is sampled proportionally to M+1, as with a uniformly sampled slot of the cone. In that latter model the centering itself fluctuates asymptotically normally with variance k/4. The row noise and its centering fluctuation are asymptotically independent, explaining 3k/4 as k/2 + k/4. Dropping the extra top index M=2^k−1 of the square convention changes a vanishing fraction.

## The free borrow chain within one row

First take a uniform k-bit J without conditioning on J≤M, and let c_i be the borrow after subtracting the first i digits from M, c_0=0. Writing m_i for the ith digit of M, the fresh independent bit gives

    E[c_(i+1) | c_i]=(1−m_i+c_i)/2.

With p_i=E[c_i], this implies p_i=(2^i−1−(M mod 2^i))/2^i. Also Cov(c_i,c_j)=2^(−(j−i))p_i(1−p_i) for i≤j, by iterating the affine conditional mean. Summing,

    E Σ_(i=1)^k c_i = k−popcount(M)−p_k,
    Var Σ_(i=1)^k c_i = 3 Σ_(i=1)^k p_i(1−p_i) + O(1),

with universal bounded error in the variance. For a uniform M, p_i is uniform on the i-bit dyadic grid. Its mean value of p_i(1−p_i) tends to 1/6. Changing the old i bits alters p_j by at most 2^(−(j−i)), giving the same bound on covariance of the Lipschitz functions p_i(1−p_i) and p_j(1−p_j), up to an absolute constant. Their empirical mean therefore converges in probability to 1/6 by an O(k) variance bound. Size-biasing uniform rows by M+1 preserves this typical-set assertion since the density ratio is bounded by 2.

For the conditional Gaussian limit, set D_i=c_i−E[c_i|c_(i−1)]. The centered sum of borrows is 2ΣD_i−(c_k−p_k), exactly. The predictable variance of D_i is an affine function of c_(i−1), since that state is binary. The covariance formula gives O(k) variance for the sum of these bounded predictable variances, uniformly in the chosen row. Its expectation is a quarter of the centered borrow variance up to O(1) (also directly by telescoping the affine recursion for Var c_i). Bounded martingale jumps and the [martingale CLT](https://doi.org/10.1214/aoms/1177693494) yield the normal limit on every sequence of rows with average p_i(1−p_i)→1/6.

## Reinstating the row boundary

The true row imposes c_k=0; then subtraction borrows are exactly addition carries for J+(M−J). Let L=ceil(4 log₂ k). Conditional endpoint probabilities given the first k−L bits depend only on c_(k−L), with oscillation 2^−L by the same affine recursion. The event c_k=0 has probability (M+1)/2^k, which is ≥1/k on typical rows. Hence conditioning changes the law through digit k−L by O(k 2^−L) in total variation. The last L borrows change the centered sum by only O(log k)=o(√k), including under conditioning. This proves the asserted quenched result.

Finally under the slot row weighting, the popcount still has the usual binomial CLT: replace the weight M/2^k by its first L high bits, at O(2^−L) error in total variation, and then all other bits remain fair and independent of those high bits. The high-bit contribution is o(√k). The uniform-row (or weighted-row) convergence in probability of the conditional characteristic functions gives asymptotic independence from the row's centered popcount. No distribution of actual prime gaps is inferred.
