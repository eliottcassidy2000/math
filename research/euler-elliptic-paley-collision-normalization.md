# Colliding translated roots still have an exact marked tournament read

In [the registered Paley cross moment](https://github.com/eliottcassidy2000/math/blob/49887407c29ca3dbf051606bd34ff3a52a80ee53/research/euler-elliptic-paley-translation-correlation.md), let f_t(x)=f(x+t), f a monic squarefree cubic, and assume t≠0 in F_p with p>3. Put d=gcd(f,f_t) monic and R=f f_t/d². Then R is squarefree of even degree 6−2deg d. Write g_t=Sh_t for the registered tournament path read and a_p=−Σχ(f(x)). The smooth normalization C of y²=f f_t satisfies the exact count

    #C(F_p) = p+2+(g_0·g_t+a_p²)/p + Σ_(x∈F_p:d(x)=0) χ(R(x)).

The last term is a **named collision correction**, and cannot in general be inferred just from the number of collisions.

Indeed the normalization uses y/d as square-root coordinate and is the smooth projective model of Y²=R(x). At a shared root a, the old character product is zero, whereas χ(R(a)) is nonzero. In fact R(a)=f'(a)f_t'(a)/d'(a)², so its sign is the quadratic character of the product of the two tangent coefficients. Away from shared roots the square d² leaves the character unchanged. The coefficient at infinity is 1 and the degree is even, giving two rational points at infinity in the normalized model. For nonzero t the gcd cannot have degree 3: equality f(x+t)=f(x) would force 3t=0 by the x² coefficient. Thus the normalized genus is exactly 2−deg d. Nonrational collisions affect the genus but contribute no rational summand to the correction.

Example: f=x(x−1)(x−2), t=2 over F₇ gives one common rational root, 0. The raw product profile is (0,0,0,−1,−1,0,0), so the uncorrected count is 7. The tangent coefficient product at 0 is 2·2=4, giving correction +1. The normalized genus-one curve has 8 rational points. For t=0 the product is a square and normalization splits into two rational components; it is a different case.

This is a local finite-field computation of the normalization, not a comparison of arithmetic heights or a rational-rank result.
