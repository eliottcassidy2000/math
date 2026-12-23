# Sparse random cut: exact critical-window law with known shore counts

2026-12-23. Independent finite random graph mathematics, extending [the fair hidden-cut critical window](https://github.com/eliottcassidy2000/math/commit/071c243c9fd5b1f8ad17716ef9b0c5775c633654). Consider a uniformly random unordered partition of n sites into two shores of prescribed sizes a=(n+Delta)/2, b=(n−Delta)/2, Delta≥0 of the same parity as n. Retain each crossing edge independently with probability p=2(log n+t)/n, t fixed; no within-shore edges. Given the graph and the two sizes (not names of shore members), ask the optimal Bayesian probability of recovering the unordered partition. This is a purely mathematical observation model.

Let lambda=e^(−t). The count register changes the exact critical-window success law.

**Theorem.**
- If Delta=0, exact recovery tends to (1+lambda/2)e^(−lambda/2).
- If Delta=d is a fixed positive integer, the limit is

    (1/2)e^(−lambda/2) E[R+1+min(d,R+1)],  R~Poisson(lambda/2).

  In particular the almost-balanced odd case d=1 gives (1+lambda/4)e^(−lambda/2). This is strictly below the perfectly balanced law, despite only a one-vertex global imbalance.
- If Delta→∞ and Delta log n/n→0, the limit is again (1+lambda/2)e^(−lambda/2).
- More generally if Delta log n/n→c>0 finite, put mu_A=lambda e^c/2, mu_B=lambda e^(−c)/2. The exact limit is

    (mu_A e^(−mu_B)−mu_B e^(−mu_A))/(mu_A−mu_B).

  The continuous limit c→0 agrees with the balanced formula. Connectivity instead tends to exp(−mu_A−mu_B), so count information and topology are distinct.

## Proof

Conditional on a particular planted partition of these sizes, let I,J be the isolated counts in its larger and smaller shores (arbitrarily label equal shores). For fixed nonnegative r,s the joint factorial moment is exactly

    E[(I)_r (J)_s] = (a)_r (b)_s (1−p)^(rb+sa−rs).

Indeed selecting the r and s named sites suppresses all rb+sa−rs distinct incident crossing edges. Since p→0, n p²→0 and the stated imbalance is O(n/log n), the factorial moments tend to mu_A^r mu_B^s with the above mu's also allowing c=0. The joint law converges to independent Poisson variables. The original small-component proof applies verbatim: for a set of size k≤n/2 the number of outgoing possible crossing pairs is at least k(n/2−k/2−Delta/2), and Delta=O(n/log n). For k≤n/log²n, its no-crossing probability is at most exp(−k log n+O(k)); a nontrivial component also requires an internal spanning tree, with probability ≤k^(k−2)p^(k−1). The sum over k≥2 up to n/log²n is O(p); for larger k≤n/2 the no-crossing bound exp(−(1/2+o(1))k log n) dominates the binomial choice. Hence with probability approaching one there is a single nontrivial component plus the I+J isolated sites.

For a graph consistent with a given partition of the known shore sizes, its likelihood equals p^E(1−p)^(ab−E), independent of *which* vertices occupy each shore. The posterior is uniform over all consistent unordered partitions. On the good core event, fix its orientation by naming the core sites that actually belong to larger planted shore as the first reference class, just for counting. This orientation is not supplied to the observer. Put r=I+J. The first core shore has a−I sites and the second b−J. A candidate partition with k of the r isolates assigned to the first reference class must have first class size either a or b. Thus k=I or I−Delta. For Delta=0 these are the same condition and must not be counted twice; for Delta>0 they are different. The number of allowed unordered partitions is

    N = binom(r,I)                         if Delta=0,
    N = binom(r,I)+binom(r,I−Delta)         if Delta>0,

where out-of-range binomial coefficients are zero. Each partition is counted once because its first reference class contains exactly the first core shore. Optimal success is 1/N. The bad core event has vanishing probability and since success is bounded we can take expectations using the displayed joint Poisson limits.

If c=0, condition on r: I is binomial(r,1/2), and in the balanced case E[1/N|r]=(r+1)/2^r. Averaging over Poisson(lambda) gives (1+lambda/2)e^(−lambda/2). If Delta=d>0 fixed, the conditional average is

    2^(−r) sum_{i=0}^r binom(r,i)/(binom(r,i)+binom(r,i−d)).
    
For i<d the summand is 1. For d≤i≤r pair i with r+d−i. Their binomial coefficients exchange and the two summands add to 1; fixed points contribute 1/2. Hence the sum is (r+1+min(d,r+1))/2. Under the Poisson law, multiplication by 2^(−r) tilts the parameter from lambda to lambda/2 and supplies factor e^(−lambda/2). This proves the fixed-d formula, including d=1. If Delta→∞, r is tight, so the second binomial coefficient vanishes with high probability.

Finally for c>0 the same tightness gives N=binom(r,I). The conditional split is binomial(r,q), q=mu_A/(mu_A+mu_B)>1/2. Then E[1/N|r]=sum_{i=0}^r q^i(1−q)^(r−i)=[q^(r+1)−(1−q)^(r+1)]/(2q−1). The Poisson generating function with parameter mu_A+mu_B gives the claimed closed expression. Connectivity is the special event I=J=0.

## Scope and three archive mechanisms

The balanced total-size register can repair ambiguity even when the observed graph is disconnected. The one-site imbalance has genuinely different critical behavior because the same unordered partition constraint allows two different core orientations relative to the prescribed larger size. This is unrelated to changing the p-thinning threshold itself.

The archive connections are [December 12 twisted coupon/core-miss count cancellation](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/05-knowledge/results/gauss_twisted_coupon_read_budget_and_core_miss_cancellation_20261212.md), [fixed-count Gilbreath joint-erasure prefix majorizer](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/heraclitus-gilbreath-1440-joint-erasure-prefix-majorizer.md), and [Chan–Pak converse-quotient entropy geometry](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/05-knowledge/results/chanpak_absolute_entropy_27_31_33/GEOMETRY.md). The new feature is a binomial posterior fiber with a complement symmetry and a known count, rather than the independent bit count. This does not establish any bound on prime gaps or an Erdős conjecture.
