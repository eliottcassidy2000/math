# A fourth-order orientation read using only the half-circle

The [endpoint bispectrum](https://github.com/eliottcassidy2000/math/blob/7050daa9f02a9eafccb6592002174775fb611a5b/research/wang-endpoint-bispectrum-orientation.md) uses frequencies 1 and 2 to distinguish the signed phase of the one-summand dyadic block in [Wang's preprint](https://arxiv.org/abs/2612.20263). The half-circle degree read erases frequency 2, but it does not require adding a different arc length. Use frequencies 1 and 3 and a fourth-order joint read. This is an odd-frequency instance of the archive's [odd/even tournament read distinction](https://github.com/eliottcassidy2000/math/blob/91602d899f6b6e8c202ab6a1be362b2d6fe61415/research/tournament-cycle-parity-odd-even-entropy-polygon.md); the two settings do not identify their underlying graphs.

Use e(t)=exp(2πit), a=αN^θ, b=α(2N)^θ, r=2^(1−θ)>1 and z=e(−(b−a)). For h=1,3, the fixed-mode asymptotic gives

    W_h = −2πih αθ N^θ μ̂_N(h)
        = e(−ha)(r z^h−1)+o(1).

Both W_h are recoverable from the continuously anchored half-circle degree function by dividing its nonzero Fourier multiplier at h. Put E=|W_1|² and T=Im(W_1³ conjugate(W_3)). Their limiting expressions at the moving z are

    E = r²+1−2r Re(z),
    T = 4r(r²−1) Im(z)³.

Indeed the imaginary part of (rz−1)³(r z^(−3)−1) is (r³−r)(3 sin t−sin 3t) for z=e^(it). Translation cancels because 1+1+1−3=0. The real part comes from the power spectrum; the sign of the imaginary part comes from the real cube root of the fourth-order read. These recover the endpoint difference up to o(1), even when it passes near a self-reflected phase, although a noisy observation need not get the sign right arbitrarily close to such a phase. No extra arc length is needed. The read uses the phased odd Fourier coefficients, **not** just their magnitudes.

## Minimal order and sharp noise exponent

Every nonzero available frequency is odd. A translation-invariant monomial has signed frequency sum zero, so no odd-order monomial exists; below degree four only quadratic magnitudes and constants remain, and neither distinguishes z from its conjugate. Fourth order is thus minimal in this phase-invariant polynomial model with the mean removed.

If both displayed observables have absolute error O(ε), cos is recovered within O(ε) and sin within O(ε^(1/3)); the elementary Hölder bound for the real cube root and the circle's chord distance give O(ε^(1/3)) phase error. This exponent is sharp even if one uses any fixed finite collection of smooth translation-invariant functions of the limiting odd coefficients. To see this, let t be the angle of z. At t=0 the coefficients r exp(iht)−1 have derivatives ihr, exactly the translation tangent ih(r−1) times r/(r−1). Every invariant observable consequently has zero first derivative at zero. For any fixed finite family of C³ such observables, the outputs at t and −t differ by O(t³) while the phase separation is of order |t|. Choosing noise comparable to that cubic difference forces the cube-root worst-case scale. The restriction to fixed smooth observables matters: this is not a lower bound for a differently normalized raw read with a supplied absolute phase origin.

This is about the leading two-endpoint profile of the sharp dyadic cutoff. It does not extend the cancellation estimate to primes or a tapered model with no endpoint term.
