# Centering the expanding square/cube Gaussian without the deep cubic weights

Use the sequential cubic-tilted natural-density model of the [growing-width Gaussian](https://github.com/eliottcassidy2000/math/blob/a6b3b91a6dfd2e7ccabc1d8f0fa05f118b09de4a/research/erdos367-935-growing-width-square-cube-crossover-gaussian.md). Let S_min be the first supported square-only factor and let a_p be its local exponent (so S_min = ∏p^(2a_p)). For each prime in the finite band k^(1/4)<p≤√k, compute:

1. In the ordinary mod-p³ phase law, m counts p² hits and j counts p³ hits. Draw m from floor(k/p²), ceil(k/p²) by linear interpolation, and j from floor(m/p), ceil(m/p) by linear interpolation conditional on m.
2. Reweight the four or fewer branches by p^(2j) alone. Let E'_p be expectation after this reweighting.

Then an explicit center is

    C_k = log S_min + 2 Σ_(k^(1/4)<p≤√k) (E'_p[m−j]−a_p) log p.

Writing m_k=E_* log S_k, the error is O(k^(1/4)+log²k), smaller than the Gaussian fluctuation scale k^(1/4)√log k. In particular the Gaussian crossover is unchanged if C_k replaces the full mean. No local recursion on higher p-adic digits is needed. Both centers also satisfy the first-order comparison

    m_k − log S_min ~ (2 + (2/3)ζ(1/2)) √k.

The first-order formula alone does not give a center at Gaussian precision.

## Error at the fluctuation scale

The [exact local law](https://github.com/eliottcassidy2000/math/blob/32adc7a2d3c4718bf201f9b14ac7d2fefde05ad8/research/erdos367-935-square-cube-all-width-crossover-breakpoints.md) gives the additional branch weight H_p(j). The possible j values across the entire local board are the two adjacent integers floor(k/p³), ceil(k/p³), since the overall residue window is consecutive. The square-only exponent m−j has range of diameter at most two. For p≤k^(1/4), using a_p in place of the exact mean therefore costs O(k^(1/4)) by the Chebyshev prime bound. Above √k the exact tilted local probability of an exact square is O((k/p²)/(1+c k/p)), and the sum against log p is O(log²k) (indeed O(log k) by partial summation on each of (√k,k] and (k,∞)).

For k^(1/4)<p≤k^(1/3), every j is at most p. On that range the defining local recursion is exactly

    H_p(j)=1+(j/p)(p^(2/3)H_p(1)−1),
    H_p(1)=(1−1/p)/(1−p^(−1/3)).

Thus H_p(j+1)/H_p(j)=1+O(p^(−1/3)). Reweighting the two j layers by these almost equal factors changes the mean of a variable of range two by O(p^(−1/3)); its sum against log p is O(k^(2/9)). For k^(1/3)<p≤√k, j∈{0,1}, and under either weight the total probability of j=0 is O(p/k): the unnormalized j=1 weight for the simplified tilt is p² E[m]/p=k/p and the exact tilt only increases it. Reweighting changes nothing conditional on j, so the local mean error is O(p/k). This costs O(1) after summing with log p. These four estimates imply the claimed precision.

## Evaluating the support displacement

In the band ε√k≤p≤√k the j=1 branch dominates. With x=k/p², f=floor x and a={x}, the probability of m=f+1 tends uniformly to (f+1)a/x by the size bias, and the minimum is f−1 for all sufficiently large k. Chebyshev bounds the small-prime error by O(ε√k); the upper tail is negligible. The prime number theorem and then ε→0 give the limiting coefficient 2 times

    ∫_0^1 (floor(t^−2)+1){t^−2}/t^−2 dt.

On the interval [1/√(f+1),1/√f], the integrand is (f+1)(1−f t²). Its integral is (2/3)(√f−√(f+1)) + 2/(3√f) − 1/(3√(f+1)). Summing up to f=N and using Σ_(f≤N) f^(−1/2) = 2√N + ζ(1/2)+o(1) gives 1+ζ(1/2)/3. This displacement comparison and the Gaussian center concern an iterated density limit, not a bound on individual windows or a proof of the unrestricted Erdős conjectures.
