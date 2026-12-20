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

## The genuine wrapping correction is beyond every inverse power of log c

The algebraic expansion above independently agrees with the [heat-profile calculation](https://github.com/eliottcassidy2000/math/blob/caa7592382e0c9dc29b49590c12fdc2e2bede11b/research/gauss-gilbreath-carry-residue-heat-profile-strong-end.md). The exact leading exponentially small remainder after the unwrapped overlap is also identifiable. Put a=A/c. Then

    1−T(c) = 2a + 2 barΦ(A) − 2 barΦ(c−A)(1+o(1)).

To see the sign and constant, use T(c)=∫(g_c−1)_+ over the centered circle, and use T_0=∫(G−1)_+ on the same cell for the single image. The latter equals 1−2a−2barΦ(A). On [−a,a], the gain in T from wrapping is exactly the integral of the extra images. The two nearest extra images contribute 2[barΦ(c−A)−barΦ(c+A)], and the farther images contribute o(barΦ(c−A)).

The contribution from outside [−a,a] is smaller. On |x|≥a+c^−2, monotonicity of G gives 1−G(x)≳A/c, while all the extra images are bounded uniformly on the whole cell by O(c exp(−c²/8)), so no new positive part appears there. Within c^−2 of either crossing the extra images are O(E), where E=cφ(c−A), and |G'| is bounded below by a fixed multiple of cA. The newly positive strip thus has width O(E/(cA)) on each side and contributes O(E²/(cA)), which is o(barΦ(c−A)) by the Gaussian tail estimate. This isolates the true wrap effect from the much larger Mills-series corrections of the unwrapped Gaussian.
