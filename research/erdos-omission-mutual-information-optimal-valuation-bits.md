# The mutual-information optimal omission bit is not the total-variation bit

[The optimal TV bits](https://github.com/eliottcassidy2000/math/blob/9c7495ab38b376ff834bbe905e403f7ebd8a5a52/research/erdos-omission-binary-local-blindness-and-optimal-marks.md) retain the sign of the local cutoff score. [Euler's centered interaction theorem](https://github.com/eliottcassidy2000/math/blob/be06da8e4673166a531db40c12eec987ceb9fa1e/research/euler-erdos-omission-optimal-multilocal-interaction-bits.md) shows that this is optimal simultaneously for every subset of primes in TV. Mutual information instead rewards the cutoff score *relative to its Bernoulli variance*. The optimal one-bit reports become divisibility by eight at two, by nine at three, and by the prime itself at every prime at least five (both sign lanes).

For a fixed nontrivial binary report at p let m_p be its limiting probability and a_p its signed cutoff correction. Let L=log X+D_lane. For fixed reports at two distinct primes, with natural logarithms, the mutual information is
```
I_X = [ a_p²/(m_p(1-m_p)) ] [ a_q²/(m_q(1-m_q)) ]/(2 L⁴) + O(L^-5).
```
Indeed the difference from independence with the actual marginals is a signed 2-by-2 checkerboard with magnitude |a_p a_q|/L² plus an exponentially smaller error on the log scale. Taylor expansion of relative entropy about that product law contributes half the sum of squared defects divided by the product probabilities. The reciprocal cell probabilities sum to 1/[m_p(1-m_p)m_q(1-m_q)] at leading order. The formula optimizes over fixed reports, not over arbitrary changing (X)-dependent rare-event tests.

**Why only thresholds are needed.** At one prime let V have the limiting valuation law, and let Y=(E V - V)log p be the centered score. For a binary report B the factor to maximize is Var(E[Y|B])=a²/[m(1-m)]. Equivalently minimize the mean squared error of two centroids. For any given partition, keep its two conditional means and assign every score to the closer mean; this cannot increase error and gives a single threshold in V. Recomputing the two centroids cannot increase error either. Thus some threshold is at least as good as every given report, even when the latter separates infinitely many valuation classes.

**Ordinary local factor.** For V>=j with j>=1, let u=2 p^(1-j)/(p+1), c=1/(p+1). The conditional mean score difference in valuation units is j-c, by the geometric tail. The one-prime factor divided by log²p is
```
J_j = u (j-c)²/(1-u).
```
Here J_2/J_1=(2p+1)^2/[p²(p+2)], so the second threshold improves at p=2 and 3 but not at p>=5. For p>=3, every ratio J_(j+1)/J_j with j>=2 is strictly below one, since it is bounded by (1/p)((j+1-c)/(j-c))². At p=2, J_3/J_2=128/125>1 and the same bound works for j>=3. Thus the positive dyadic optimum has J=64/45 at j=3; the triadic optimum has J=49/80 at j=2.

**Negative local factor at two.** The mean valuation is 11/6. For j>=2 the tail probability is u=2^(1-j) and the score difference is j-5/6. Thus J_2=49/36, J_3=169/108, and J_4=361/252, with all later ratios less than one by the same tail bound. The first threshold gives only 121/180. This retains the dyadic optimum j=3. Its factor, and the exact comparison with the TV-optimal threshold j=2, depend on the lane.

So keeping the signed score maximizes absolute transferred mass, whereas the normalized entropy test retains a different and more selective binary digit. This concerns the restricted incidence law, not finite graph hosts or any cryptographic setting.
