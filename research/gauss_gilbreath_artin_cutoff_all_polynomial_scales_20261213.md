# A delay equation for the Artin wheel at all polynomial scales

The quadratic-tail cutoff factor agrees with [Kaczynski's independent calculation](https://github.com/eliottcassidy2000/math/commit/570e1c10b8e2c866aa09acb7e0e1a9623540221d). A more general ingredient is useful for longer edited tails: **each new polynomial range admits another number of unsieved Artin factors**, giving a finite simplex integral and one delay equation. This only prices the arithmetic cutoff. A three-tail geometric domain and a consecutive-prime occurrence theorem are separate requirements.

Use the notation of [the two-tail calculation](https://github.com/eliottcassidy2000/math/commit/3d76dc4338214bb8a2ab9ee3a402b68e6914ddd5). Under [Hooley's GRH hypothesis](https://eudml.org/doc/150785), let delta be the base-2 Artin density and F(X)~C X/(log X)^delta the permanently allowed odd-integer count (by [Wirsing](https://eudml.org/doc/160852)). Let F_k(x) count odds with no Artin prime divisor at most k.

For every fixed theta>0 and c>0,
```
F_k(c k^theta) ~ C c k^theta B(theta) / (log k)^delta,
B(theta) =
  sum_(j=0..floor(theta)) (delta^j/j!) *
    integral_(t_i>=1, sum t_i<theta)
      (theta - sum t_i)^(-delta) prod_i (dt_i/t_i).
```
The j=0 term is theta^(-delta). The statement is uniform in c in a compact subinterval of (0,infinity), with theta fixed. At theta=2 it recovers the previously computed quadratic factor. At theta>2 a genuinely new term counts two large Artin factors. No conjectural uniformity as theta grows with k is claimed.

## Finite product decomposition and endpoint bound

Write an allowed number uniquely as n=m*q_1*...*q_j, where every q is an Artin prime >k (record multiplicity) and m is counted by F. Here j<=floor(theta) for large k. Removing repeated q's costs at most x sum_(p>k)p^(-2)=O(x/k); distinct factors can be ordered and divided by j!. Fix a small epsilon>0 and first treat m up to the upper bound x/(q_1...q_j) only when that upper bound is at least k^epsilon. Uniformly on this part, insert the asymptotic for F. The reciprocal Artin prime measure in coordinate t=log q/log k converges on bounded intervals t>=1 to delta dt/t by partial summation of Hooley's count. Its j-fold product converges on the truncated simplex; the boundary planes have zero mass. The effect of log c/log k tends to zero there. This gives the stated integrals except for the piece with theta-sum t_i<epsilon.

For the missing part, count even all cases with m<=k^epsilon and single out one q_j. Whenever that prime is possible it is >k, so Chebyshev bounds the number by O(x/(m*q_1*...*q_(j-1)*log k)). Sum first over m and the remaining primes. The latter reciprocal sum is O_theta(1) for each of the boundedly many factors, because k<q<=x. Also sum_(m<=k^epsilon) f(m)/m = O((epsilon log k)^(1-delta)) by the F estimate and partial summation. The result is O_theta(epsilon^(1-delta) x/(log k)^delta), after k tends to infinity first. This controls the singular simplex edge at integer theta as well, without a spurious extra term from the zero-volume layer.

## A one-variable clock

Extend B(theta)=0 for theta<=0. For 0<theta<=1, B(theta)=theta^(-delta). For each fixed theta, the integrals are convolutions of the function theta^(-delta) on the positive line with the kernel 1_(theta>=1)/theta. Taking Laplace transforms for z>0 and summing the convolution series gives
```
L[B](z) = Gamma(1-delta) z^(delta-1)
            * exp(delta integral_1^infty exp(-zt) dt/t).
```
Differentiate the transform. Inverting gives
```
theta B(theta) = (1-delta) integral_0^theta B(t)dt
                    + delta integral_0^(theta-1) B(t)dt,
```
where the latter integral is zero when theta<=1. Thus the exact leading coefficient satisfies theta B'(theta)=delta*(B(theta-1)-B(theta)) almost everywhere. The delayed source is not decorative: dropping it would model a wheel that continued to exclude Artin primes up to the full largest offset. The formula transfers to any fixed power-size odd affine coordinate range once the geometry and any dependencies between the coordinates are justified.

## Large fixed exponents match the Euler product

The delay also gives a fast convergence after taking the k-asymptotic. Let L_n be the supremum of |B'| on [n,n+1] for n>=3; these are finite because B is continuous for positive t and the delayed argument stays bounded away from zero there. For n>=4,
```
L_n <= (delta/n) max(L_(n-1),L_n),
```
by integrating B' over the last unit interval in the delay equation. Since delta/n<1, L_n<=(delta/n)L_(n-1). Thus B converges to a limit with a factorial tail bound. Using the Laplace expression and integral_z^infty e^(-v)dv/v = -log z-gamma+o(1), that limit is Gamma(1-delta)e^(-gamma delta). In particular C times the limit equals c_A/2, just the odd Euler-product coefficient. This is an iterated limit (k first, then theta); it does not imply uniformity when the exponent grows with k.
