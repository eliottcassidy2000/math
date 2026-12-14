# A unit-translated divided read is exactly invertible on a mixed fold support

This strengthens the [translated divided-carry order test](https://github.com/eliottcassidy2000/abstract-structures/blob/4f18045a987e35a758d504e2a0694c1a36db321e/abstract-concepts/gilbreath-growing-affine-rank-and-fold-cube-divided-carry.md), and applies to [dependent binomial cubes](https://github.com/eliottcassidy2000/math/blob/d94be4b714099ede402ebc1f87a9c8790c8af18a/research/rule90_dependent_binomial_fold_cube_exact_mixed_defect_20261214.md), including a support whose defect survives over Q.

Fix one nonempty support S of size h in the formal fold cube, upper coefficient ideal I=intersection(I_i:i in S), and lower coefficient ideal J=product(I_i:i in S). Let e_S be its Boolean idempotent monomial, and z=g e_S with g in I. Suppose the indicated divided Frobenius reads exist, as in the cited chart algebra. The two reads at z and 1+z recover the **whole class** g mod J, not just its additive order. No purity of g and no assertion that its unshifted divided read vanishes are needed.

Subtract the two readings. Since delta_p(1)=0 and the coordinate-power endomorphism is additive, the coefficient on e_S of the difference is
\[
w=-g-\sum_{j=2}^{p-1}\frac{\binom pj}{p}g^j.
\]
The coefficients are integral. This polynomial defines a well-defined bijection from I/J to I/J as a set. Indeed I^h is contained in J: in any product of h factors in I, assign one factor to each edge ideal. Thus every such coefficient is nilpotent modulo J with the uniform bound h. Write the above polynomial as F(X)=-X+O(X^2). Its formal inverse has integer coefficients, obtained by solving for coefficients successively with the unit linear coefficient -1. Evaluating its truncation in degrees less than h recovers g. Equivalently start with g_0=0 and iterate
\[
g_{k+1}=-w-\sum_{j=2}^{p-1}\frac{\binom pj}{p}g_k^j
\quad(\bmod J);
\]
the error gains one factor of I per iteration, so h-1 iterations suffice. Because w=g times a unit in R/J, its annihilator equals the annihilator of g. The statement applies as well when the upper coefficient ideal is any ideal between J and I, including a stronger facewise relaxation.

## At p=3 the inverse is the Catalan series

There is an exact rather than numerical Catalan connection:
\[
w=-g-g^2,\qquad
g=-\sum_{n=1}^{h-1} C_{n-1}w^n\quad(\bmod J).
\]
Indeed the inverse over formal series is (-1+sqrt(1-4w))/2, with integer coefficients given by the Catalan recurrence, and nilpotence truncates it. This does not divide by 2 or invert any residue prime in the actual comparison ring. At p=2 the read is merely -g, hence has a linear inverse. More generally the reversion remains integral without a new ramification denominator.

As a check, for the toy support I=(t), J=(t^5), with g=t at p=3, the read is -t-t², and the inverse is -w-w²-2w³-5w⁴ mod t^5. The coefficients 1,1,2,5 are genuinely the branch reversion coefficients, not an arithmetic coincidence. Only the **subtracted** two-read observation is guaranteed to have this recovery property: neither the ordinary Frobenius alone nor the single unshifted divided read supplies it.

The recovery is supportwise because J is an ideal in the *coefficient ring*. The whole edgewise-algebra/generated-algebra quotient need not be a ring, and this argument does not claim simultaneous recovery across a real comparison fan or construct an absolute shtuka.
