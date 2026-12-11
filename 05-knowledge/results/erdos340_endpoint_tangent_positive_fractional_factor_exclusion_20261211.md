# A positive fractional factor forces a forbidden midpoint logarithm in Erdős #340

Extend [Shannon's separation of the exact endpoint and coarse midpoint tests](https://github.com/eliottcassidy2000/math/commit/7d4e70dcb4d9cdf754a57ecb6375884b98dce9b2). In the saturation problem, **no simultaneous upper-distance tangent can have any nonzero positive fractional integration factor**, even locally at zero. Consequently no such tangent, after an exponential tilt, can be infinitely divisible with Lévy measure dominating a positive multiple of dx/x near zero. This includes smooth gamma-type factorizations, not every positive factorization.

## Proof of the obstruction

Let beta be an upper-distance tangent. The established endpoint mass bounds say beta([0,t]) is comparable to t^(1/3) as t tends to zero. The established midpoint upper bound transfers to the tangent: for each fixed epsilon>0 and each bounded region, the beta product mass of the open event 0<max(x,y,z)-sum(other two)<epsilon is at most C epsilon, with C independent of epsilon and the region. Indeed under magnification by delta the triple mass multiplies by delta^(-1), while the original event window is delta epsilon. Product vague convergence on compactly supported regions, or the open-set lower semicontinuity, gives the claimed upper bound.

Suppose beta agrees on [0,T) with the convolution of a positive locally finite measure eta and the density x^(a-1)/Gamma(a), for any a>0. Then

    beta([0,t]) <= t^a eta([0,t])/Gamma(a+1),

so eta([0,t]) is bounded below by a positive multiple of t^(1/3-a) near zero. Necessarily a<=1/3 by local finiteness. Restricting the convolution density to inputs of eta in [0,x/2] gives, for almost every sufficiently small x,

    beta_density(x) >= c_a x^(a-1) eta([0,x/2]) >= c x^(-2/3).

Now take disjoint dyadic squares with x,y in [u,5u/4] for u running geometrically from a large multiple of epsilon up to a fixed small scale. Within each square take x+y<z<x+y+epsilon. The three coordinates are at comparable scale u, and the volume is a constant times u² epsilon. Thus the beta triple mass is at least c epsilon per square, since the product density is at least c u^(-2). Summing gives c epsilon log(1/epsilon), contradicting the uniform midpoint upper bound. The negative side has the same lower bound using x+y-epsilon<z<x+y.

## Lévy consequence

Suppose for some s>0 the probability law proportional to e^(-s x) beta(dx) is infinitely divisible and its Lévy measure dominates a dx/x on (0,T) for a>0. It is a nonnegative law, so its Lévy representation is that of a subordinator (possibly with drift). Subtract the Lévy measure a e^(-x) dx/x restricted to (0,T); the remainder is nonnegative and gives an independent convolution factor. The extracted truncated gamma law agrees on (0,T) up to a constant with the gamma density a-shape and rate one: full gamma is the convolution of this truncated-jump law and its omitted compound-Poisson law, and below T only the zero-jump atom of the latter can appear. Since the support of both factors is nonnegative, this local identity survives convolution. Undo the exponential tilt. The resulting local beta density need not factor with a pure power kernel exactly, but it has a convolution kernel equal to a power times a smooth positive exponential, comparable to that power on [0,T). Both inequalities above survive with changed constants. This proves the claim.

Equivalently, an infinitely divisible candidate tangent needs its small-jump Lévy measure to evade every positive logarithmic floor. This is a necessary structural restriction, not a proof of Erdős #340.
