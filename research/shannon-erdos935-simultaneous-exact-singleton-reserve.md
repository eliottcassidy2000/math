# Exact high-prime singleton reserve simultaneously across widths

Fix 0<eta<1. For n chosen uniformly among the integers in [X,2X), let W(n,k)=product of n through n+k−1 and R(n,k)=log P_{>k}(W(n,k)), with only valuation-one primes in P. Then

    sup_{ceil(X^eta)≤k≤X}
    | R(n,k)/k − log W(n,k)/k + log k − γ + G((n−1)/k) | → 0

in probability, where γ is Euler's constant and

    G(a)= ∫₀¹ [floor((a+1)/u)−floor(a/u)−1/u] du.

In particular the second-order reserve is log W−k log k+γk+o(k) throughout polynomial sublinear widths (uniformly up to o(X)). At macroscopic width retain the multiplier phase −kG. For example G(1)=γ+2log 2−2≈−0.036490, a different correction from the [singleton-overlap profile](https://github.com/eliottcassidy2000/math/blob/375b2702ff04e75cdcd442d091ba7db49e4d9a6d/research/shannon-erdos935-overlap-sublinear-and-macroscopic-profile.md), which weights the upper half of prime sizes differently. This is unconditional on the density-one set; it says nothing about the remaining worst starts.

## Split total mass, not just overlap

Exactly R=log W−A−B, where A is the whole log mass at p≤k, and B is the whole log mass at p>k with valuation at least two. The [Hadamard maximal bound](https://github.com/eliottcassidy2000/math/blob/ff9084185ad2e0e368775c9447ba71ba4fe4c834/research/erdos935-unconditional-all-width-maximal-square-reserve.md) gives sup_{k≥K} B/k=o_P(1) by taking K=ceil(X^eta). It remains to compute A to o(k), simultaneously rather than one k at a time.

The separate-residue mean of A is a(k)=k Σ_{p≤k} log p/(p−1)=k(log k−γ+o(1)). Indeed, the quantitative prime number theorem implies existence of lim_{z→∞}(Σ_{d≤z} Λ(d)/d−log z) by partial summation. Abelian summation and the Laurent expansion of −ζ′/ζ at 1 identify the constant as −γ. The additional terms p≤k<p^j sum to O(k^(-1/2)): for p≤√k each tail is O(log p/k), and above √k the tail is O(log p/p²).

## Sublinear uniformity from monotonicity and Fourier concentration

For each k≤X/(log X)^8 retain in A only powers p^j≤k. The omitted actual mean is O(√k+k/√X), by counting marked divisibilities at each site (period error at most 1/X) and using Σ_{p^j≤3X,j≥2}log p=O(√X). The omitted separate-residue mean is O(√k).

Group the retained powers prime by prime. After centering, one group's frequencies have prime-power denominators ≤k and cannot coincide with another group's frequencies. Its absolute range is at most log k, since each multiple count fluctuates by at most one per power. Parseval and Chebyshev's prime bound give total coefficient squared norm O(k log k). The [dual large sieve](https://doi.org/10.1112/S0025579300004708) gives average square ≤C(1+k²/X)k log k. At each k the normalized tail and normalized variance are therefore respectively O(k^(-1/2)+X^(-1/2)) and O(log k/k+k log k/X).

Apply Markov and Chebyshev on a geometric mesh between X^eta and X/(log X)^8, of ratio 1+O((log X)^(-2)), including both integer endpoints. There are O(log³ X) mesh widths. With probability 1−o(1), the largest normalized error on the mesh tends to zero (even testing error 1/log X works). Between mesh points A(n,k) is nondecreasing in k, since both the block and prime bound grow. The comparison k(log k−γ) changes by o(k) over each mesh gap, giving A=a(k)+o_P(k) simultaneously below this cutoff.

## Macroscopic profile from the remaining primes

If X/(log X)^8≤k≤X, take y=X/(log X)^10. For p≤y each prime-power multiple count differs from k/p^j by at most one; summing over p^j≤3X costs at most π(y)log(3X)=O(y). The centered tail of the theoretical mean past 3X costs O(ky/X). Both are o(k). For p>y there are no squares, and the exact centered read is floor((n+k−1)/p)−floor((n−1)/p)−k/p, up to O(k/p²) from centering the theoretical powers. Convert its prime-weighted sum into its integral using the same quantitative prime number theorem and multiplier intervals as in the [overlap profile](https://github.com/eliottcassidy2000/math/blob/375b2702ff04e75cdcd442d091ba7db49e4d9a6d/research/shannon-erdos935-overlap-sublinear-and-macroscopic-profile.md). There are O(log^10 X) multiplier intervals; log-power 25 in the prime number theorem suffices. Because the integrand is bounded by one, extending the centered integral to zero costs at most y. Thus A=a(k)+kG((n−1)/k)+o(k) uniformly above the cutoff. The bounded primitive of {t}−1/2 gives G(a)=O(1/a), so G is negligible uniformly below the cutoff. Combining with the maximal B bound proves the assertion.
