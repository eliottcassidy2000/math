# Fixing the failure count changes the half-guard variance

Let C_N be the optimal normalized half-guard cost from the [three-state optimizer](gilbreath-half-guard-three-state-minimum-by-failure-pattern.md), for a uniformly shuffled synthetic word of N letters with exactly floor(N/2) failures. Then
```
   (C_N−8N/11)/sqrt(N)  converges in law to  Normal(0,2394/14641).
```
This differs from the independent fair variance 378/1331 established in [Hadamard's ordering law](https://github.com/eliottcassidy2000/math/blob/05c16a3b3307c150bdf8362aad723c8b107de572/research/gilbreath-half-guard-typical-ordered-pattern-cost.md); its fixed-count part gave the same limiting mean but not this fluctuation law. Neither sampling model is asserted for consecutive primes.

## Compute the bivariate covariance before conditioning

Use the reverse five-state edge-potential model and notation from that paper. The stationary probabilities in states a,b,c,d,e are (2,4,1,2,2)/11. For one random fair letter, subtract the mean reward 8/11 and add the Poisson adjustment h(next)−h(state), where h=(-2,0,1,5,−5)/11. This gives a bounded martingale increment Z, with pass/failure values
```
   (-6,6), (-8,8), (0,0), (4,-4), (-3,3), all divided by 11.
```
Let X equal the failure indicator minus 1/2, so its pass/failure values are (−1/2,1/2). The pair (Z,X) is a martingale difference. Conditional variances and covariance average by the finite-state ergodic theorem. The two original centered totals differ from these martingale totals by bounded endpoint corrections. Specifically the asymptotic covariance matrix is
```
   Sigma_11 = 378/1331,   Sigma_22 = 1/4,
   Sigma_12 = (2*3 + 4*4 + 1*0 + 2*(-2) + 2*(3/2))/121
            = 21/121 .
```
Conditioning will remove the variance 4*(21/121)^2, leaving 2394/14641. A bivariate CLT alone does not justify this conditioning on an event of probability of order N^(-1/2); the needed exact-lattice step follows.

## Fourier inversion on the count, and why there is no competing saddle

For the unadjusted edge reward Y and uncentered failure indicator F, put
```
   M(z,w)_(ij) = sum over letters sending i to j of (1/2) exp(zY+wF).
```
Its simple eigenvalue lambda(z,w) near (0,0) is analytic, since M(0,0) is primitive. The expectation of exp(z sum Y + w sum F) is an initial row times M(z,w)^N times the all-ones column. Near zero it has a leading scalar analytic amplitude, equal to 1 at zero, times lambda^N, plus an exponentially small remainder (finite-dimensional spectral projection). The gradient of log lambda gives the asymptotic means; its Hessian is Sigma, by differentiating this finite-matrix expansion and the covariance calculation above.

For real -pi≤t≤pi with t≠0, the spectral radius of M(0,it) is strictly less than 1. To attain equality in the stochastic triangle bound, an eigenvector of modulus-one eigenvalue would have to have constant coordinate moduli by irreducibility, and equality would have to hold on every labeled transition. The pass self-loop at state b (label F=0) forces its eigenphase to be 1; the failure self-loop at state e (label F=1) then forces exp(it)=1. Contradiction. Compactness gives a uniform spectral gap away from zero, including when a reward marker iz with z=O(N^-1/2) is added.

The conditional characteristic function at u is the ratio of Fourier integrals for the event sum F=floor(N/2), with numerator also marking the centered reward by iu/sqrt(N). On putting t=y/sqrt(N), the mean count term cancels that event's Fourier factor up to o(1). The centered leading integrand tends to
```
   exp(−(Sigma_11 u² + 2 Sigma_12 u y + Sigma_22 y²)/2).
```
For fixed u the zero-neighborhood tails are dominated by a constant times exp(−c y²): the Hessian count entry is positive, and the mixed term is bounded by Young's inequality; the remaining Taylor terms are absorbed by shrinking the neighborhood. The complement is exponentially small by the uniform spectral gap. Divide by the same integral at u=0 and complete the square. The limit is exp(−(Sigma_11−Sigma_12²/Sigma_22)u²/2), proving the conditioned Gaussian law. The bounded endpoint potential changes neither limit.

For any fixed even finite N this conditioning is exactly uniform among words with N/2 failures. Thus the smaller variance is from removing the fluctuation in the number of failures, not from a correction to the dynamic program.

## The exact constant term in the fixed-count mean

For f=floor(N/2), the mean itself is
```
   E[C_N | f] = (8/11)N + 610/1331 + o(1)  for even N;
                (8/11)N + 148/1331 + o(1)  for odd N.
```
Here is the coefficient calculation, not just a fit to the variance. Write p=f/N and use t as the count marker. The count-weighted expected cost has generating function near t=1
```
   (1+t)^N [ N m(t/(1+t)) + c(t/(1+t)) + exponentially small ],
```
by the same simple eigenvalue and projection, with the bounded terminal adjustment included. The mean rate m(x) is the [stationary rate from the original shuffle note](https://github.com/eliottcassidy2000/math/blob/05c16a3b3307c150bdf8362aad723c8b107de572/research/gilbreath-half-guard-typical-ordered-pattern-cost.md). At x=1/2 the Poisson adjustment gives c(1/2)=36/121: starting state a contributes h(a)=−2/11, the stationary average adjustment is −3/121, and the terminal potential averages 5/11. The same constant also appears in [Neményi's independent-word calculation](https://github.com/eliottcassidy2000/math/blob/0f5003bff09b650d04e193f3cb902424ba38950f/research/gilbreath-half-guard-shuffled-word-cost-law.md).

Divide the coefficient of t^f by binomial(N,f), evaluating near the exact saddle t=p/(1−p). Set u=t/(1+t). For polynomials of degree at most two the coefficient ratios of 1,u,u² are exactly 1,p,f(f−1)/(N(N−1)). Thus the centered linear term has zero coefficient and the centered quadratic term has ratio −p(1−p)/(N−1). Expand m(u) to degree two about p and c(u) to degree zero. In the saddle integral the cubic remainder is O(N^(−3/2)) after normalization, by the centered Gaussian decay of |1+t|^N along the circle; the circle away from the saddle is exponentially small using the same non-aliasing loops as above (also for the differentiated matrix product). Hence
```
   E[C_N | f] = N m(p) + c(p) − (p(1−p)/2) m''(p) + o(1).
```
Now m(1/2)=8/11, m'(1/2)=84/121 and m''(1/2)=−1712/1331. The curvature correction is +214/1331. Rounding the failure count down for odd N adds the offset −m'(1/2)/2=−42/121. This gives the two constants. Exact fixed-count transfer multiplication gives the centered offsets about 0.458614 at N=512 and 0.111130 at N=513, consistent with the respective limits.

[Hadamard](https://github.com/eliottcassidy2000/math/blob/983434922d59aeeec0fd03df551d13bb742f1ac3/research/gilbreath-half-guard-typical-ordered-pattern-cost.md#conditioning-on-exact-counts-the-shuffle-also-has-a-clt-with-smaller-variance) and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/eeadc91a89a937a84f08e461b5e7ebc10e005351/research/ramanujan_gilbreath_half_guard_fixed_count_gaussian_variance.md) independently obtained the same conditioned variance.
