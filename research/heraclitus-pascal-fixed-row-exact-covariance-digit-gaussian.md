# Exactly which deterministic Pascal rows have a Gaussian carry clock?

Fix a base b≥2 and a row M≥1, of true base-b length k. Choose J uniformly in {0,…,M}. Let S count carries in J+(M−J). The [typical binary row law](https://github.com/eliottcassidy2000/math/blob/5a85a7aaee3471f362410260c5403a6082a8ccfb/research/erdos-gilbreath-carry-clock-quenched-row-variance.md) has variance scale k/2. For deterministic rows, length is not the correct condition: the exactly centered and standardized S converges to Gaussian **if and only if** the number of interior digits plus the number of adjacent direct switches between 0 and b−1 tends to infinity. For b=2 this says precisely that the number of bit switches must diverge. In odd prime base this is the deterministic-row version of [the Pascal valuation register](https://github.com/eliottcassidy2000/math/blob/da03129b1104db8818598419bb8bb8b976b49a98/research/nemenyi-gilbreath-odd-base-pascal-ledger-carry-parity.md). The same digit diagnostic appears in [the square-window carry transfer](https://github.com/eliottcassidy2000/math/blob/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9/research/heraclitus-fermat-square-window-gaussian-digit-criterion.md), but there is no row endpoint in that model.

## Exact row covariance including the boundary

Write T=M+1, B_i=b^i, r_i=M mod B_i, L_i=B_i−1−r_i, Q_i=floor(M/B_i), p_i=L_i/B_i. The borrow c_i after digit i is the indicator of J mod B_i > r_i. In the uniform row its mean is μ_i=Q_i L_i/T. For i≤j the number of J with both borrows is

    Q_j L_i (L_j+B_i−L_i)/B_i.

In fact only the Q_j full blocks of length B_j can have borrow j. The high residue interval in each ends at B_j−1, and its L_j entries consist of full blocks of length B_i and a terminal block of length L_i (equivalently use L_j≡L_i mod B_i). Within each full or terminal block exactly L_i entries have borrow i. This also handles L_i=0. Subtracting the product of the means gives the positive covariance

    Cov_row(c_i,c_j) =
      (B_i/T) p_i(1−p_i) (Q_j + μ_j),     i≤j.

For comparison the free J on the complete length-k digit interval has Cov_free(c_i,c_j)=b^(i−j)p_i(1−p_i), by iterating the conditional expectation. Since T≥b^(k−1), summing the endpoint corrections gives bounded error uniformly in the row: |μ_i−p_i|≤B_i/T, and |(Q_j+μ_j)−T/B_j|≤1, so the covariance correction is at most B_i/T. Sum with multiplicity O(k−i+1). Therefore

    E_row S = k − digit_sum_b(M)/(b−1) + O_b(1),
    Var_row S = [(b+1)/(b−1)] Σ_(i=1)^k p_i(1−p_i) + O_b(1).

The variance prefactor is the sum of the two-sided geometric covariances. The mean follows from p_i=(b−1−d_i+p_(i−1))/b, with d_i the digit read at step i and p_0=0. The exact joint and marginal counts were replayed for 1,062 complete rows in bases 2,3,5,7,10, totaling 13,360 pair checks.

## All deterministic sequences, not just typical rows

Let I count digits strictly between 0 and b−1 and H count adjacent occurrences 0,(b−1) or (b−1),0. An interior digit sends p_i a base-dependent positive distance away from both endpoints. So does a direct extreme switch: just before it, p is in the opposite extreme digit's interval, and the next update puts it in [δ_b,1−δ_b] for δ_b=(b−1)/b². Conversely, along a constant extreme run p or 1−p decreases geometrically; a run contributes at most a base-dependent constant. There are at most I+H+1 such runs. Hence

    c_b(I+H) ≤ Σ p_i(1−p_i) ≤ C_b(1+I+H).

If I+H diverges, first prove the CLT for the free row. Its centered borrow c_i−p_i equals (c_(i−1)−p_(i−1))/b plus the bounded martingale difference D_i. Thus its centered sum equals b/(b−1) times ΣD_i minus a bounded endpoint. The conditional variance g_i(c_(i−1)) of D_i is a bounded nonnegative affine function of a binary state. For i≤j, affine regression gives |Cov(g_i,g_j)|≤C_b b^(i−j) E g_i: the slope of g_i times Var(c_(i−1)) is bounded by E g_i, since either of the two nonnegative endpoints can carry the larger value. Therefore the variance of Σg_i is O_b(EΣg_i). As the free borrow variance diverges, so does EΣg_i by the martingale identity and the bounded endpoint. The predictable variance concentrates, and the bounded-increment martingale CLT proves the claim.

Now set L=ceil(log_b(2+Var_free S)). Conditioning on c_k=0 changes the law of the first k−L digits by O_b(b^−L) in total variation: its conditional likelihood depends on their last state with oscillation b^−L, and its unconditioned probability is T/b^k≥1/b. The sum of the last L borrows is o(sqrt(Var_free S)). The exact row and free means and variances differ by O_b(1), so normalization transfers. Finally, if I+H does not diverge, along some subsequence the variances are bounded. After standardization the support is a lattice with spacing bounded below, which cannot converge to the continuous Gaussian (choose a subsequence of spacings and origins, or use tightness on bounded intervals). Zero variance makes standardization undefined, not Gaussian.

For example M=b^(k−1) has growing length but only one extreme transition in binary (one interior digit in higher base); except for J=0,M, the deficit k−1−S equals the initial number of zero digits of J and converges to a geometric law instead. In contrast alternating binary rows have p_i converging in alternation to 1/3 and 2/3, so their conditional variance is 2k/3+O(1), strictly larger than the typical k/2. Neither row law asserts a distribution for actual prime gaps.
