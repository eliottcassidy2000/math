# The tower's Stern leftover is singular, with the Rule 90 radius dimension

For the [phase-resolved Stern leftover limit](https://github.com/eliottcassidy2000/math/blob/4578dae3bea098dbcd243a93d1516958edd1f7b9/research/weil-marked-tower-stern-leftover-phase-distribution.md), call the rescaled limit (Y_u) at dyadic phase (u\in[1,2]). It has the exact representation

    Y_u/u = K_u + X_u,      K_u and X_u independent,
    Pr(K_u=k) = Stern(k+1)e^(−uk) / H(u),      k=0,1,2,…
    law(X_u)(dx) = e^(−ux) μ(dx) / ∫e^(−uv) μ(dv),   0≤x≤2,
where (H(u)=\sum_{k\ge0}\mathrm{Stern}(k+1)e^{-uk}) and (\mu) is the unconditioned geometric Rule 90 radius digit law (sum_{j\ge1}\xi_j2^{-j}) with uniform ternary digits. In particular (Y_u) is **singular and exact-dimensional**, of the same dimension as the Rule 90 radius measure (about 0.9887658714) for **every** (u). Changing the phase changes the law but not its dimension.

## Split at unit weight

For the nonnegative digit indices use (K_u=\sum_{j\ge0}2^j D_j). Almost surely only finitely many digits are nonzero, since the upper-scale failure probabilities are summable. Every hyperbinary representation of (k) has Boltzmann weight (e^{-uk}/H(u)), so their Stern count gives the stated lattice law.

For negative indices the independent digit probabilities are precisely the exponential tilt of the uniform digits by their weighted sum (X\in[0,2]). This follows first for finitely many digits; the exponential tilt converges uniformly as the upper bound on the omitted weight tends to zero. Thus the nonlattice part (X_u) is a positive bounded-density tilt of the pure Rule 90 digit law. The two parts are independent before adding, and the integer part drops out of (Y_u/u\bmod1).

## Why discretely adding the two parts does not smooth the law

The radius measure on either half of ([0,2]) is a reflection of the other, up to normalization. Its [information dimension is exact-dimensionality, not just an entropy estimate](https://github.com/eliottcassidy2000/math/blob/6caaca3a68189ef5b78046b7974872e00ea4e584/research/rule90-radius-information-dimension-certified-entropy.md). Bounded positive density changes preserve the ball-local dimension. A countable union of translates of a Lebesgue-null support is still null, so adding (K_u) gives no density. For exact dimensionality, let (
u_i) be a translated component and (
u) their positively weighted mixture. Since (
u_i\ll\nu), at (
u_i)-almost every point differentiation of measures gives (
u_i(B(x,r))/\nu(B(x,r))\to d\nu_i/d\nu(x)>0). Thus the mixture has the same local dimension there. Intersect these full-measure assertions componentwise; they cover (
u)-almost every point. Dilation by (u) does not change the dimension.

This strengthens the [Stern padding identity](https://github.com/eliottcassidy2000/math/blob/867795ac771af018383ae3ea8b098fcb2fa22cfe/research/heraclitus-marked-tower-stern-padding-quotient.md): the exact dyadic dimension is transferred because the carrier is retained and the tilt is bounded on its nonlattice part, not just because both counting problems happen to use the Stern sequence. It makes no assertion about the Rule 30 center or an arbitrary automorphism tower.
