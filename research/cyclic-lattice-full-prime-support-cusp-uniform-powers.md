# Arbitrary prime powers leave the primorial cusp crossover unchanged

**PROVED for a uniformly random cyclic index-N lattice, not a prescribed basis.** Let
`
 N_y=prod_(p<=y) p^(k_p),  k_p>=1 arbitrary,
 V_y(R)=(N_y/R²) Pr(lambda_1<=R),    R²<N_y.
`
The exponent array may vary arbitrarily with y. The [primorial cusp law](https://github.com/eliottcassidy2000/abstract-structures/blob/d186135c1199d1638afb0e8697579d5701a2756b/abstract-concepts/cyclic-lattice-short-vector-exact-cusp-law.md#critical-primorial-scale-an-exact-limiting-profile) holds with the same constants uniformly over all such arrays:
- If log R/log y tends to u>0, then V_y(R) tends to (3/pi) times the Dickman CDF at u.
- Uniformly for 1<=R<=y, there is the sharper expansion
`
 V_y(R)=C_y [(3/(pi zeta(2))) log R + B_y + o(1)] as R→∞,
 C_y=prod_(p<=y)(1+1/p)^(-1).
`
The error is uniform in y and all exponents. The bounded second term B_y, specified below, can depend on the exponents. In particular V_y(R)~(3 exp(−gamma)/pi) log R/log y uniformly whenever R→∞ with R<=y, even when log R/log y tends to zero.

## The critical law is stable under prime-power upgrades

In the exact size-biased direction formula, write the multiplier exponent at p as S_p. The indicator B_p'=1_(S_p>=1) is Bernoulli with probability 1/(p+1) **regardless of k_p**. Also Pr(S_p>=s)=p^(−s)/(1+1/p) for 1<=s<=k_p, so the expected total extra logarithmic weight from exponents above one is bounded by sum_p log(p)/[p(p−1)]. Coupling with the squarefree bank thus changes the scaled logarithm by O(1/log y) in L¹. The squarefree weighted Bernoulli law is the [Dickman approximation of Bhattacharjee and Goldstein](https://arxiv.org/abs/1706.08192), in exactly the 1/(p+1) version. Its CDF is continuous. If the scaled multiplier is a fixed epsilon below log R/log y, the argument of f in the direction formula is at least y^epsilon, where f tends uniformly to 3/pi; if it is above, the argument is below 1 and f vanishes. The intervening probability tends to zero as epsilon decreases. This proves the critical law.

## An elementary harmonic convolution below y

Write f(x) for half the ambient primitive vector count in a disk of radius x, divided by x². Put c=3/pi. The exact direction formula and local probabilities give
`
 V_y(R)/C_y = sum_(d<=R) a(d) f(R/d)/d,
 a(p^s)=1−1/p (1<=s<k_p),   a(p^k_p)=1,
 a(p^s)=0 (s>k_p).
`
For primes above y set k_p=1 in this auxiliary multiplicative function; they never affect the sum for R<=y. Factor a=1*h by Dirichlet convolution. The nonzero h at positive powers are h(p)=-1/p, h(p^k_p)=1/p, h(p^(k_p+1))=-1 when k_p>=2. When k_p=1 the only one is h(p²)=-1. Consequently sum |h(q)| q^(−1+eta) is bounded uniformly in the exponent array for any fixed 0<eta<1/2, by the absolutely convergent bounding Euler product. The local sum of h(p^s)/p^s is always 1−p^-2. Thus the full sum of h(q)/q is 1/zeta(2), independent of the array.

For a real X growing, use f(x)=c+O(log(2x)/x) to obtain
`
 T(X)=sum_(d<=X) f(X/d)/d = c log X + C0 + o(1),
 C0=c gamma + integral_1^infty (f(x)−c) dx/x.
`
Indeed subtract c inside the sum and use the Riemann sum for (f(1/t)−c)/t on (0,1]. It is piecewise continuous away from zero with finitely many jumps on each compact interval there; at zero the absolute bound is O(log(2/t)), which uniformly controls the discrete tail as well. The constant term c gamma comes from the harmonic sum.

Now sum h(q)T(R/q)/q. For q<=sqrt R the error in T is uniformly o(1); for q>sqrt R the positive eta moment bounds all needed tails with a logarithmic factor tending to zero. This yields
`
 B_y=C0/zeta(2) − c sum_(q>=1) h(q) log(q)/q.
`
The sum is absolutely and uniformly convergent. The extra convention k_p=1 above y changes the coefficient at most by a tail that tends to zero as y grows. Mertens gives C_y~zeta(2) exp(−gamma)/log y, proving the sharp subcritical equivalent.

The universality is for full prime **support**; inserting higher powers is harmless at leading scale, whereas omitting a positive fraction of the small primes can change the multiplier's limiting law. This compares image-lattice shapes, not entries of a constrained basis or an absolute shtuka.
