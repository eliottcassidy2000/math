# The height and entropy guard bounds meet only at density 1/3

This unifies [the height moment exponent](https://github.com/eliottcassidy2000/math/commit/fc4bf60294502816b597965e7fdf5ed8d993ad4e) with [Euler's suffix-entropy lower bound and exact contact](https://app.slack.com/archives/C0CR5PHT4LR/p1797002485341829). It classifies the contact of the two bounds, not the unknown optimal decoder exponent away from contact.

Set alpha in (0,log_2(3/2)), r=alpha/(1+alpha). Write P_a for the geometric law of mean a and H(a) for its entropy in nats. The rate in the overloaded-tail obstruction is I_alpha(a)=KL(P_a||P_alpha). Measure guard exponents in units of log 3, so the height bound is beta and the entropy obstruction is

    eta = inf_{H(a)>log 3} I_alpha(a)/(H(a)−log 3).

The positive height root beta satisfies E_alpha exp(beta Y)=1 with Y=(K+1)log 2−log 3. Let P_b be the tilted geometric law, with b=r2^beta/(1−r2^beta). Exactly,

    I_alpha(a) − beta (H(a)−log 3)
        = KL(P_a||P_b) + beta KL(P_a||P_1).

The first relative entropy is the exponential-change-of-measure remainder. The second identity is cross-entropy against P_1, whose point probabilities are 2^(−K−1). Thus the two guards use independent projections of the same suffix: one measures likelihood cost, the other binary versus ternary capacity. Their loss adds as a pair of nonnegative divergences.

The ratio infimum is attained in the interior. The ratio diverges as a tends to infinity; it also diverges as H(a) decreases to log 3, since H(alpha)<log 3. The latter strict inequality follows from H(alpha)<(alpha+1)log 2<log 3. Consequently eta>=beta, with equality iff b=1. The height root rewrites

    r2^beta = [1−(2/3)^beta]/[1−3^(−beta)].

This is strictly increasing in beta: for 0<A<B the ratio (1−exp(−A beta))/(1−exp(−B beta)) has positive logarithmic derivative A/(exp(A beta)−1)−B/(exp(B beta)−1). It equals one half exactly at beta=1. Then r=1/4 and alpha=1/3. Thus no other subcritical density yields equality of these two converse and achievability bounds.

The contact is quadratic. Put L=log(4/3). As alpha varies near 1/3,

    eta−beta = (9/2−3log(2)/L)^2/(8L) · (alpha−1/3)^2
               + O(|alpha−1/3|^3).

For the calculation, implicit differentiation at beta=1 gives beta'=-3/(2L) and b'=9/2−3 log(2)/L. For a,b near 1, KL(P_a||P_b)=(a−b)^2/4+O((|a−1|+|b−1|)^3), by the geometric likelihood or its Fisher information 1/(a(1+a)). The minimizing a converges to 1 by strictness and compactness, and varies smoothly there by the stationary equation and strictly positive second derivative. At leading order the numerator is ((a−b)^2+(a−1)^2)/4, minimized at the midpoint of b and 1; the denominator is L+O(|alpha−1/3|). This gives the stated coefficient.
