# Large deviations for the prime precision of a Mondrian square

Continue the [folded-normal law](https://github.com/eliottcassidy2000/math/commit/f5e891e0518ab5ef14d22f6815b1fa2838823720) and the [exact low-layer transfer](https://github.com/eliottcassidy2000/math/commit/2c19427d3b656a2df6f8338b4cb73e54410ec5d3). Fix p>24 prime and choose n uniformly from p^J,…,p^(J+1)−1. Let E be the p-adic valuation of the least integer side of the corresponding square. For every 0<δ<1/2,
[
\lim_{J\to\infty}\frac1J\log\Pr\{E\ge(1/2+\delta)J\}=-I_p(2\delta),
\qquad I_p(x)=\sup_{t\ge0}\{tx-\log\lambda_p(t)\},
]
where a=(1+1/p)/2 and λ_p(t)=a cosh(t)+sqrt(a² cosh²(t)−1/p). The rate is exactly that of the parity chain without a valuation mark. A tile count divisible by a large power of p does not supply a cheaper competing way to have high precision.

## Upper bound including all valuation strata

Let k=v_p(n) and discard the one initial endpoint, of probability O(p^−J). If 0≤k≤J, the last k signs of the J-sign word are all +. Indeed for odd n we use m=n, and floor(n/p^i) stays odd for i≤k; for even n we use m=n−1 and floor((n−1)/p^i)=n/p^i−1 is odd. Thus writing S for the sum of the first J−k signs, the stage formula becomes 2E=J+k+|S|. This holds exactly, not by treating the valuation and parity as independent.

The stratum k has probability at most p^−k. Conditional on it and the parity of n, the upper J−k signs are the original stationary two-state parity chain reweighted by a terminal factor bounded uniformly in J,k. To see this write n=p^k u with u a unit of base-p length J−k+1. The leading digit is uniform on 1,…,p−1, the interior digits are uniform and independent, and the nonzero last digit has each parity equally often. These upper sign floors are the same for n and m, since their difference of at most one is below the floor threshold for i>k. In fact the last-digit parity conditioning does not change the upper word in this stratum. The degenerate case J=k has no upper signs. Therefore for fixed t≥0 the moment of exp(t|S|) is at most C_t λ_p(t)^(J−k), by the positive two-state matrix or the sum of the positive- and negative-tilt moments.

The exponential Markov bound on the union of strata is at most a constant times
[
\exp(-2\delta tJ)\lambda_p(t)^J
\sum_{k=0}^J \left(\frac{e^t}{p\lambda_p(t)}\right)^k .
]
The ratio is at most 1/(pa)<1 because the spectral radius dominates the positive-stay diagonal a exp(t). Consequently the geometric sum costs no exponential factor. The omitted endpoint does not dominate: I_p(x)≤I_p(1)=−log a<log p. Optimizing the bound gives the claimed limsup.

## Matching lower bound

Restrict to k=0, a stratum of positive probability. The prefix sign word in this stratum is the stationary two-state chain (the last digit is independently a nonzero digit and is not among the sign reads). Its normalized log moment function converges to log λ_p(t). For 0<x<1 the derivative of this function takes the value x at a finite t>0. Exponential tilting gives concentration at x under the tilted law: differentiating the Perron-eigenvalue expansion gives normalized mean tending to x and variance O(1/J). Tilting at x slightly larger than 2δ gives a matching lower bound for S≥2δJ; then let x decrease to 2δ. The same lower bound works via the negative tail. No claim is made about large deviations across all possible Mondrian tilings.
