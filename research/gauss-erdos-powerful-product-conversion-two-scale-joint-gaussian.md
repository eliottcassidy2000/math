# Erdős #367/#935: the powerful product and its conversion fluctuate independently at different scales

Let $P_k(n)=\sum_{0\le i<k}\log B_2(n+i)$ and $C_k(n)=\log B_2(\prod_{0\le i<k}(n+i))-P_k(n)$, where $B_2(x)$ keeps the full prime power when its valuation is at least two. Choose n uniformly in [1,H] with k→∞ and k=H^{o(1)}. Write $\mu=\sum_p (\log p)(2/p^2+1/[p^2(p-1)])$ and let ν_k be the sum of the exact uniform local residue means of C_k. Then
$$
\left(\frac{P_k-k\mu}{k^{1/4}\sqrt{\log k}},\frac{C_k-\nu_k}{\sqrt{k\log k}}\right)
\Longrightarrow (Z_B,Z_C)
$$
with **independent centered Gaussians**. Their variances are, respectively,
$$
  V_B=2\int_0^\infty \{u^{-2}\}(1-\{u^{-2}\})\,du,
  \qquad V_C=8\log 2-4-\log\pi.
$$
For the conversion variance and prior univariate model see [Riemann](https://github.com/eliottcassidy2000/math/blob/fd6007f443899926c70fa652a84ce3e8e984beb8/research/riemann-erdos-growing-window-powerful-seam-typical-and-uniform.md) and [Erdős](https://github.com/eliottcassidy2000/math/blob/a063c87b106147f9b46941c5623a1d8a397d4385/research/erdos-367-935-conversion-gaussian-fluctuations.md). The new assertion here is the raw powerful-product Gaussian and its independence from the conversion.

## Split the two prime budgets

Let N_q count the multiples of q in the window. In the Haar residue model the variables at distinct primes are independent, and N_q is a deterministic floor plus a Bernoulli variable of mean {k/q}. The contribution to P_k at p is
$$
   (\log p)\big(2N_{p^2}+\sum_{j\ge3}N_{p^j}\big).
$$
The mean is exactly kμ. The centered j≥3 sum is negligible in L² after the first normalization. For each j≥3 independence across primes and the bound
$$
\sum_p(\log p)^2\min(1,k/p^j)\ll k^{1/j}(\log(2k))^2
$$
give L² norm O(k^{1/6} log k) for j≤log₂k+1. For larger j one can bound the sum by O(k 2^{-j}) using the convergent sum with denominator p³. Apply the triangle inequality in L² over these levels. No independence within one prime is needed. The p² term has variance $4\sum_p (\log p)^2\psi(k/p^2)$ with ψ(x)={x}(1−{x}). The prime number theorem, scaling p=u√k, gives the displayed V_B. The ends u≤δ and u≥R are bounded after normalization by O(δ) and O(1/R) in the iterated limits, using ψ≤1/4 and ψ(u⁻²)≤u⁻². On a compact subinterval the integrand is continuous (the fractional-part jumps have zero limiting endpoint value). The centered terms satisfy the bounded-summand central limit theorem after truncation.

Put Y=k^{4/5}. The p>Y powerful contributions are negligible already in L¹ without centering: their total mean is O(k log(2Y)/Y). But the p≤Y centered conversion contributions are negligible in L², with variance O(Y log²k). Indeed the conversion contribution is (log p) times N_p−N_{p²} if N_p≥2, and zero otherwise, so its oscillation per prime is at most a fixed constant times log p. The two truncated readouts now use disjoint sets of primes and are exactly independent in the Haar model. The normalization remainders vanish.

## Transfer to integer starts

In the retained powerful read drop powers p^j>k⁴. In Haar measure the expected discarded value at p≤Y is bounded by O(kY log k/k⁴). The same deletion and the p>Y deletion are negligible at real starts in [1,H]. To see this, for each q=p^j≤H+k the average N_q differs from k/q by at most k/H (sum over the k sites). Summing that error with weights over j≥2 and p^j≤H+k is O(k log²(H+k)/√H). The mean bounds consequently apply to actual starts as well.

For every fixed mixed moment of the retained powerful sum and the retained conversion sum, a tuple of d prime contributions is periodic modulo a product of at most d prime powers, each at most k⁴ (conversion needs only p² and p<k). Each centered local term is O(log k): the number of tested levels at p times log p is at most 4 log k. The difference of the mixed moments between real starts and the independent residue model is therefore O_d(k^{5d}(log k)^d/H) before normalization, which tends to zero. Bounded-summand moment convergence in the residue model follows by expanding moments into repeated prime indices, with blocks of size at least three negligible, so the Gaussian mixed moments transfer. The discarded centered small-prime conversion terms are negligible also in real L² by applying the same transfer to their second moment. Joint convergence follows.

Pointwise upper bounds are untouched. This locates the powerful product itself on a separate, smaller prime scale, rather than treating it as additional conversion noise.
