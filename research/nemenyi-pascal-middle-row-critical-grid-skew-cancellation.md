# All critical carry ratios have simple crossings, and skewness cancels to next order

This sharpens the [middle-row finite residue correction](https://github.com/eliottcassidy2000/math/blob/5e624f86836964dcfcb6293a52d97f900ee551fd/research/nemenyi-pascal-middle-row-wrapped-edgeworth-grid-phase.md). It removes the simple-crossing hypothesis and gives an O(k^−2) approximation using only an even correction on the exact residue grid.

Fix an odd base and the all-middle k-digit Pascal row. Let C have mean μ, variance σ², and cumulants κ_j. For integer b with b/σ in a compact subinterval of (0,∞), put c=b/σ, x_r=(r−μ)/b, and define the even function

    F(x) = g_c(x) − 1 + κ_4 g_c''''(x)/(24 b^4).

Then

    TV(C mod b, uniform) = (1/(2b)) Σ_(r=0..b−1) |F(x_r)| + O(k^−2),

uniformly on that compact interval for fixed base. Thus the entire order-k^(-3/2) *density* correction from boundary skewness can be omitted for TV if the even correction is evaluated on the real grid; replacing the grid by an integral would still lose a larger term.

## Two crossings for every c

Poisson summation gives g_c(x)=theta_3(πx,r), r=exp(−2π²/c²). In the [Jacobi product, NIST DLMF §20.5.3](https://dlmf.nist.gov/20.5.E3), the x-dependent factors are 1+2r^(2j−1)cos(2πx)+r^(4j−2). They are strictly positive, and each logarithmic derivative is strictly negative for 0<x<1/2. Derivatives sum locally uniformly (also uniformly in c in any such compact interval), so g_c'(x)<0 throughout that half circle. The mean equals 1 and the function is nonconstant, hence there is exactly one crossing a(c) in (0,1/2) and its reflection, both simple. By compactness their slopes are bounded away from zero for c staying in any fixed compact subinterval. The implicit function theorem also makes a(c) smooth. Consequently F has exactly one pair of simple crossings for large k, uniformly there: outside small neighborhoods g_c−1 stays away from zero, and inside them the derivative of F keeps the same sign.

For reference the critical continuum TV T(c)=∫|g_c−1|/2 satisfies

    T'(c) = −2 g_c'(a(c))/c³ > 0.

Indeed ∂_c g_c = −c^−3 g_c'', by its Fourier coefficients. Differentiate the integral over the above-uniform arc; its moving endpoint contributes zero. This derivative is separate from the finite lattice term.

## Why the leading skew term can be dropped

By the [all-middle borrow spectrum](https://github.com/eliottcassidy2000/math/blob/5d04b0481c4012602c20b32ac47bae0176562085/research/euler-gilbreath-middle-row-boundary-skewness.md), κ_3=O(1) and κ_4=O(k). Repeat the residue Fourier proof of the earlier correction, now retaining the cubic term in the characteristic function. The same Gaussian majorant for the frequencies and the sixth-order bulk remainder give, uniformly in r,

    b Pr(C≡r mod b)−1 = F(x_r) + H(x_r) + O(k^−2),
    H(x) = −κ_3 g_c'''(x)/(6b³).

The sign in H comes from the negative exponential in the inverse Fourier transform. The fifth cumulant is O(1) and the outstanding even-order error is O(k t^6), so at frequency t=2πh/b the post-cubic remainder, including quadratic products of correction terms, sums to O(k^−2) against the Gaussian majorant.

The odd function H and its first derivative are O(k^−3/2). Linearize |F+H| on the grid: any nonlinearity is confined to intervals of length O(k^−3/2) around the simple crossings, with O(1) grid points, and adds O(k^−3/2)/b=O(k^−2). The remaining term is the grid average of sign(F)H. Its continuum integral vanishes exactly by even/odd symmetry; as a periodic piecewise smooth function it has total variation O(k^−3/2). Any shifted uniform b-point average differs from its integral by at most total variation divided by b (partition into cells and bound the oscillation on each cell). Thus the leading skew term averages to O(k^−2) even when μ is not aligned to the grid. This is a carry-row mixing result, not a prime-gap or cryptographic statement.
