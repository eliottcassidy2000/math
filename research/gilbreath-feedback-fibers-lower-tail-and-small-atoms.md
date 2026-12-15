# Tiny feedback fibers are not described by the log-scale lower tail

Use the [feedback fiber moment series](https://github.com/eliottcassidy2000/math/blob/07b3abf608b9caadf87e1e1e9003709d14baf9dc/research/gilbreath-feedback-norm-fiber-moments-and-extremes.md) and [Shannon's attainable-target count](https://github.com/eliottcassidy2000/math/blob/92d366b0ea7e524a0bfcf00e56fa9e6adc69194b/research/gilbreath-finite-feedback-norm-count-and-fibers.md). In the uniform attainable-target model, the atoms at one and two shortest laws behave very differently. A binomial-looking log-scale lower tail cannot be substituted for the singleton atom.

Let I(X)=∏_(f inert)(1−X^deg f)^(-1), and K=I(1/4)^(1/2). As in the count, Z(X)/L(X)=1/(1−2X). Local Euler factors give Z/L=I(X)^2/I(X²), so

    I(X)=(1−2X)^(-1/2) I(X²)^(1/2).

A fiber has size one iff there are no split factors. Its counting series is I(X²). Hence there are none at odd degree, and at degree n=2m their number is asymptotic to K 2^m/sqrt(πm). Dividing by the total attainable count gives, for even n,

    Pr(F=1) ∼ 2 sqrt(2) · 2^(−n/2).

A fiber has size two iff exactly one split factor occurs, with multiplicity one. Let S(X)=Σ_(f split) X^deg f. Then the counting series is I(X²)S(X), and

    S(X)=(1/2) log(1/(1−2X)) + analytic remainder on a disk of radius >1/2.

To see this, take the log of the split Euler product from the moment calculation. Terms involving prime powers of exponent ≥2 have absolute convergence for |X|<2^(−1/2), as do the inert corrections; log(1−X) also causes no issue. Since I(X²) is analytic at X=1/2 with value K², extracting the coefficient of the logarithm gives ∼K² 2^n/(2n). More directly convolve its geometric-decay rescaled coefficients against 1/n. Hence at all large n,

    Pr(F=2) ∼ K sqrt(π) / sqrt(n).

So the probability of one shortest law is exponentially smaller than the probability of exactly two (and zero in every odd degree).

For context the same moment proof gives, for all fixed real s, log E[F^s]/log n → (2^s−1)/2. The Euler product estimates work in a small complex neighborhood of any real s: the regularized factors converge uniformly and α(s)=2^(s−1)>0 on the real center. Thus the usual differentiable log-moment large-deviation argument gives, for log F/log n, the convex rate on x>0

    I_rate(x) = (x/log 2) log(2x/log 2) − x/log 2 + 1/2,

at speed log n. One can obtain the lower bound at x>0 by tilting by the unique real s with 2^(s−1)log 2=x and using the same uniform moment expansion for concentration under the tilt; Chernoff gives the upper bound. The continuous limiting value at x=0 is 1/2 for neighborhoods; this does not assign probability n^(−1/2) to the *exact singleton* F=1. Indeed F=2 already lies in every sufficiently wide neighborhood of x=0 as n grows, while the singleton event remains exponentially rare. This distinction is specific to the short law count in the feedback norm model and does not model the prime data.
