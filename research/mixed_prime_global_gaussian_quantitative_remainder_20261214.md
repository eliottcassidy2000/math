# A quantitative error bar for the global Gaussian sheet-bank minimum

For the first n prime sheets, let S=Σp, Q=Σp², P=max p, and let M denote the minimum normalized cost of any trade attaining the full denominator. The [global fluctuation lower bound](https://github.com/eliottcassidy2000/math/blob/9a070f5283acf17e71e24d150c3a747be97eb96b/research/mixed_prime_global_gaussian_lower_bound_for_first_primes_20261214.md) and the [parity relay upper bound](https://github.com/eliottcassidy2000/math/blob/afe1a0cf15434aabe3b89d24a7ceaef70af73af5/research/mixed_prime_parity_relay_closes_global_gaussian_asymptotic_20261214.md) give an asymptotic. They also give the following explicit two-sided bound, with absolute implicit constants for large n:

    S/2 + sqrt(Q/(2π)) − O(Q_small/sqrt(Q) + (P Q)^(1/3))
      ≤ M ≤ S/2 + sqrt(Q/(2π)) + O(P + (P Q)^(1/3)),

where Q_small=Σ_{p≤2 sqrt(S)}p² within the bank. In particular the lower error is O(sqrt(Q)/(log n)^(3/2)), and the upper error is O(n^(4/3) log n). The missing small-sheet variance is charged at order Q_small/sqrt(Q), not sqrt(Q_small). This uses a smooth absolute-value test and does not depend on a local central limit theorem or on any unproved parity at the median.

## Smooth comparison with the exact variance

For any finite set of weights p≤P, compare X=Σ ε_p p/2 (independent fair signs) with Z normal of variance Q'/4, where Q' is the squared-weight sum of that set. Smooth |x| to f_h(x)=sqrt(x²+h²); the pointwise error is at most h, and ||f_h'''||∞≤3/h² by differentiation. Replace the signed summands one at a time by independent normals with their same variances. In each replacement, condition on all other terms. Taylor's constant, linear and quadratic contributions agree. The absolute error is O(h^(−2) p³), since either summand has third absolute moment O(p³). Thus

    |E|X| − sqrt(Q'/(2π))| ≪ h + h^(−2) Σ p³ ≪ (P Q')^(1/3)

on choosing h=(P Q')^(1/3). This short argument gives sufficient error without importing an optimal Wasserstein Berry–Esseen constant.

For the lower bound apply the prior finite inequality at L=2 sqrt(S) to the large sheets, where Q'=Q−Q_small, and retain half the sum of all sheets except 2 and 3. A trade of cost above 2S trivially satisfies the lower bound. The loss between the two Gaussian absolute moments is bounded by a constant times Q_small/sqrt(Q), by rationalizing sqrt(Q)−sqrt(Q−Q_small). For the upper bound the forced parity relay pays only O(P) over the full Rademacher absolute moment. This proves both inequalities.

For first-prime banks, P is of order n log n, S is of order n² log n, and Q is of order n³ log² n. The ordinary prime number theorem also bounds Q_small by O(L³/log L), so Q_small/sqrt(Q)=O(n^(3/2)/sqrt(log n)). The smoothing error is O(n^(4/3)log n) and therefore smaller on the lower side. This quantifies which part of the budget prevents reaching the largest-prime third-term scale: cutting away the small-sheet variance, not Gaussian approximation or failure to realize the denominator.
