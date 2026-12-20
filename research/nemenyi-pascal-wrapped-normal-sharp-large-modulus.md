# The critical wrapped-normal residue profile: sharp large-modulus end

For the [critical Pascal-row residue profile](https://github.com/eliottcassidy2000/abstract-structures/blob/0e1702dc4e0275ecf3ac0e20854b0dc1cbfeb3b5/abstract-concepts/pascal-row-residue-critical-wrapped-normal-profile.md), write

    g_c(x) = c Σ_(j∈Z) φ(c(x+j)),   T(c) = (1/2) ∫_0^1 |g_c(x)−1| dx.

Here φ is the standard normal density and c is the limit of modulus divided by within-row standard deviation. The profile is strictly increasing in c, and its near-unmixed end has the sharp expansion

    1−T(c) = (2/c)[A + 1/A − 1/A³ + O(A^−5)],
    A = sqrt(2 log(c/sqrt(2π))),      c→∞.

In particular the remaining overlap is of order sqrt(log c)/c, not just the Gaussian width 1/c. This describes the universal critical profile after the row local limit; it is not a uniform second-order claim for arbitrary finite Pascal rows.

## The overlap and the threshold

The identity 1−T(c)=∫min(g_c,1) holds since the two densities have equal mass. On the centered circle [−1/2,1/2] compare g_c with the single nearest image G(x)=cφ(cx). The pointwise extra contribution of wraps is nonnegative; its integral is exactly 2 barΦ(c/2). Since min(y,1) is 1-Lipschitz, that is also an upper bound on the error in the overlap. For all sufficiently large c, the crossings G=1 are ±A/c, strictly inside this interval. Thus

    ∫_(−1/2)^(1/2) min(G,1)
      = 2 A/c + 2 barΦ(A) − 2 barΦ(c/2).

It follows that 1−T(c)=2A/c+2barΦ(A)+O(barΦ(c/2)). Because φ(A)=1/c, two integrations by parts in the Gaussian tail give barΦ(A)=c^−1(A^−1−A^−3+O(A^−5)). The Gaussian wrap error is exponentially smaller. The extra sqrt(log c) is the radius at which the peaked density falls to the uniform density threshold, not an inflation of the standard deviation.

## Why the profile is strictly monotone without a crossing theorem

If c_1<c_2, the wrapped density g_(c_1) is the convolution of g_(c_2) with a wrapped centered Gaussian of variance c_1^−2−c_2^−2. This convolution kernel is strictly positive everywhere on the circle. The continuous function g_(c_2)−1 has integral zero, is nonzero (its first Fourier coefficient is positive), and has both strictly positive and strictly negative sets of positive measure. At every point, integrating against the positive kernel makes the absolute-value triangle inequality strict. Integrating over the circle gives T(c_1)<T(c_2). Together with the [small-c first-harmonic end](https://github.com/eliottcassidy2000/abstract-structures/blob/0e1702dc4e0275ecf3ac0e20854b0dc1cbfeb3b5/abstract-concepts/pascal-row-residue-critical-wrapped-normal-profile.md), this gives one continuous strictly ordered critical scale; there cannot be two different asymptotic modulus-to-noise ratios with the same limiting distance.
