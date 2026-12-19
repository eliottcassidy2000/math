# A sixth of ordinary partition marks take two automorphism steps

Sample a partition of n uniformly, with its unordered blocks serving as ordinary one-level marks in the tagged permutation model. In the [exact carry classification](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), height two occurs precisely if there are r>=2 singleton blocks and exactly one block of size r. Height zero means all parts are distinct; the remaining partitions have height one. The limiting probabilities of heights 0, 1, 2 are **0, 5/6, 1/6**. Conditional on height two, the scaled number of singleton blocks, πr/sqrt(6n), converges to the sum of independent rate-2 and rate-3 exponentials.

## Exact count

Let P(x)=∏_{j>=1}(1−x^j)^(-1). With r fixed, remove the r ones and the single r-block, then exclude both sizes 1 and r from the remainder. The generating function is x^(2r)(1−x)(1−x^r)P(x). Summing gives the second-height generating function

    P(x) [x^4/(1+x) − x^6/(1+x+x²)].

For n=4 through 20 the height-two counts are 1,0,1,1,3,1,6,4,9,9,17,15,30,29,47,52,79. For example 1+1+2 is the first, and no partition of 5 takes two steps.

## Limit with the singleton scale

Write a=π/sqrt(6n), p(N) for unrestricted partitions and q(N)=p(N)−p(N−1), extending by zero for negative N. From the first term of [Rademacher's partition series](https://www.pnas.org/doi/10.1073/pnas.23.2.78), the smooth approximation to p(N) is the derivative of sinh(π sqrt(2(N−1/24)/3))/sqrt(N−1/24) times 1/(π sqrt 2), with exponentially smaller error. Thus taking a first difference gives q(N)~πp(N)/sqrt(6N). In particular, uniformly for s bounded by a fixed multiple of sqrt n, q(n−s)/[a p(n)]−exp(−as) tends to zero. For s<=n/2, this ratio is O(exp(−as)), by the smooth first difference and sqrt(n)−sqrt(n−s)>=s/(2 sqrt(n)). The terms with s>n/2 are exponentially negligible even after summing O(n) of them, by monotonicity of p.

The joint probability of height two and singleton count r is [q(n−2r)−q(n−3r)]/p(n). The local limit and the exponential bound turn its sum over ar in a fixed interval into the integral of exp(−2u)−exp(−3u) on that interval. The integral over positive u is 1/6. Normalizing gives density 6(exp(−2u)−exp(−3u)), exactly the convolution of the two exponential laws. Finally the distinct partition generating function is ∏(1+x^j). At x=e^(−t) its logarithm is at most ∫_0^∞ log(1+e^(−tv))dv=π²/(12t); optimizing the coefficient bound yields exp(π sqrt(n/3)), exponentially smaller than p(n).

The distribution pertains to uniform unordered one-level partitions, not to uniformly sampled groups or to all automorphism towers.
