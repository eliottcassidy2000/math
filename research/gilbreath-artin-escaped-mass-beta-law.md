# Escaped Artin log-mass has a beta law, with an explicit first correction

Continue the [marked Artin first moments](https://github.com/eliottcassidy2000/abstract-structures/commit/dd4b44813dd98cbe96db03379304d791eff16db5) and the [colored factor partition](https://github.com/eliottcassidy2000/math/commit/51b21a68456aa5a846ea0b42fae7ba3326bbd44e). In the fixed-cap limit followed by polynomial exponent theta→infinity, let M_theta be the total normalized log mass from Artin primes above the wheel cutoff. Write delta for the Hooley-conditional Artin density. The mean tends to delta, but the mass does **not** concentrate there:
```
 M_theta → Beta(delta,1−delta).
```
For every fixed integer m>=1, write (delta)_m=delta(delta+1)...(delta+m−1), (delta)_0=1. The quantitative formula is
```
 E[M_theta^m] = (delta)_m/m!
              − delta(1−delta)(delta)_(m−1)/[(m−1)! theta]
              + O_m(theta^(-2)).
```
In particular the limiting variance is delta(1−delta)/2. These are statements about the iterated admissible-shape limit, not prime tuples and not a growing-theta uniform estimate at finite k.

## Why the rising factorial appears

Write B(t) for the unmarked cutoff coefficient and b for its positive limit. Expand the m-th power of the sum of the marked masses. Each partition pi of the m occurrences into l distinct selected factors has block sizes m_1,...,m_l. Its contribution, by the same marked-simplex rule as the first moment, is
```
delta^l / B(theta) × integral_(u_i>=1/theta, sum u_i<1)
           B(theta(1−sum u_i)) product_i u_i^(m_i−1) du.
```
The leading simplex integral is product Gamma(m_i)/Gamma(m+1). Summing the numerators over partitions, delta^|pi| times product (m_i−1)! counts permutations with each cycle weighted by delta, hence gives (delta)_m. These moments determine the beta law on [0,1]. Equivalently, in the PD(1) limit the two independently marked sets of gamma jumps have gamma total masses with parameters delta and 1−delta; their ratio is beta.

## First correction: the outer simplex face versus a missing singleton face

The all-scale Laplace transform is Gamma(1−delta) z^(delta−1) exp(delta E_1(z)), where E_1(z)=−gamma−log z+z+O(z²). Hence the constant term after subtracting b/z is b delta:
```
 integral_0^infinity (B(t)−b) dt = b delta.
```
The integral and its first absolute moment converge by the factorial tail estimate and the integrable near-zero singularity. Write I_pi=product Gamma(m_i)/Gamma(m+1). On the full simplex the replacement of B(theta(1−sum u)) by b adds b delta m I_pi/theta+O_m(theta^(-2)): radial integration supplies slice factor m I_pi s^(m−1) at sum s, and then set t=theta(1−s).

Restoring u_i>=1/theta removes b m I_pi/theta for each singleton block (m_i=1). Every other removed face, overlap of two removed faces, and interaction of a removed face with the B−b correction is O_m(theta^(-2)). For example, on one removed coordinate strip use the bounded simplex slice density in the remaining coordinates and the finite absolute integral of B−b; if it is the only coordinate the strip lies far from the residual singularity. The denominator B(theta) differs from b factorially little.

Finally the sum of singleton counts with the permutation weights is m delta (delta)_(m−1), by choosing one distinguished fixed point and permuting the others. The residual-face and singleton-face corrections combine to the stated negative coefficient. In particular the above-wheel mass keeps order-one fluctuations even though its mean settles to the ambient prime density.


## The count and mass have a nonvanishing mixed covariance

This beta limit is also obtained by [Euler's independent moment proof](https://github.com/eliottcassidy2000/math/commit/101b8f0079ca33f7fc9ddaa341bccb23ecc6a0d6). Keeping the first correction from the two faces gives an additional comparison of count and mass. Let J_theta count the escaped Artin factors. In J_theta M_theta the terms using the same factor contribute exactly E[M_theta]. The distinct terms contribute
```
delta² / (theta B(theta)) × integral_(1<=t<=theta−1) dt/t
                                  integral_(1<=s<=theta−t) B(theta−t−s) ds .
```
The inner integral equals b(theta−t−1)+O(1), uniformly in t, since B−b is absolutely integrable. Hence the distinct contribution is delta²(log theta−1)+O(log theta/theta). Together with E[J_theta]=delta log theta+O(1/theta) and the first-moment correction above,
```
   Cov(J_theta,M_theta)=delta(1−delta)+O(log theta/theta).
```
Independent Bernoulli colors conditional on the exposed factor sizes do not make the total count independent of the total size; the same selected atoms enter both.
