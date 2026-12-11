# The supercritical Syracuse height has a reverse perpetuity

The [dense height theorem](https://github.com/eliottcassidy2000/math/commit/355e48563ed52bc4115cc6907567b4de1a39e00e) gives the escape exponent above alpha*=log_2(3/2). Reading from the other end resolves the order-one factor. Let X_i count delays at site i=0,...,k−1, chosen uniformly with sum d, and let t=3/2. The exact (unscaled rational) address is A=sum_i t^i times the binary weights spent at i. Its normalization by 2^d is

    J_k = A/2^d
        = sum_{i=0}^{k−1} t^i 2^(−X_0−...−X_(i−1)) (1−2^(−X_i)).

Thus for d/k->alpha>alpha*, J_k converges in law to the positive, almost surely finite perpetuity

    J = (1−2^(−K)) + t 2^(−K) J',

with K geometric on nonnegative integers of mean alpha and J' an independent copy. The direction is the reverse of the low-density fractional-height result; it reads *early* slots, not late ones.

**Uniform convergence and moment spectrum.** Prefixes of any fixed length converge to independent geometric occupancies by stars and bars. More quantitatively, for prefix length i<=k/2, its conditioned law is bounded by a constant multiple of the iid law at matching mean d/k: the remaining negative-binomial maximum atom is O((k−i)^(-1/2)) while the conditioning mass is of order k^(-1/2). For i>k/2 the ratio is O(sqrt k) by bounding the numerator by one. Thus if p>0 satisfies

    rho_p = t^p/[1+alpha(1−2^(−p))] < 1,

the p-th moment of the i-th summand is bounded by C rho^i up to k/2 and C sqrt(k) rho^i afterwards, with fixed rho<1. Norm triangle inequality or p-subadditivity controls the total and kills the tail uniformly as the prefix cutoff grows. This proves convergence in law and, using a slightly larger exponent, convergence of the p-th moments. There is a unique positive root beta of rho_p=1 (strict log convexity, negative initial derivative, divergence at infinity). At and beyond beta the limiting moment is infinite by the strictly positive additive term with positive probability, exactly as for the forward perpetuity. Truncation forces finite-width moment divergence. Its logarithmic upper-tail slope is −beta: apply the tilted-walk argument at the root to the product of the multipliers, then require the independent next additive term to be at least 1/2. This is the supercritical counterpart of the [forward moment spectrum](https://github.com/eliottcassidy2000/math/commit/fc4bf60294502816b597965e7fdf5ed8d993ad4e).

**Dense decoder consequence.** The address integer used by the minimum-address decoder is 2^(k−1+d)J_k. For conductor 3^(k+g), its threshold is

    J_k < 3^(k+g) / 2^(k−1+d).

Center g at ((d+k−1)log 2−k log 3)/log 3. Along any subsequence where the centered guard tends to u and 3^u is a continuity point of J, the guaranteed success tends to Pr(J<3^u). In particular a constant extra guard *above the leading linear scale* gives any prescribed accuracy. At alpha=1 the reverse perpetuity has beta=1, so a guard offset u leaves failure at most C_p 3^(−p u) for any p<1. This refines the leading-rate contact; it does not prove that the actual decoder error matches the height distribution at bounded offsets.
