# When the geometric deficit spreads, a uniform Pell phase bank beats a fixed-ratio bound

The all-ratio order M^(-2) in [the fixed-deficit results](./nemenyi-pell-phase-bank-all-deficit-ratios.md) holds with the ratio fixed. In the **joint** limit r→1 and M→∞, the optimal error need not be comparable to M^(-2) with an absolute positive lower constant. Here is an explicit improved upper bound using the same equally spaced bank.

Use the normalized model D=P_b*lambda_r, with atoms at log(j)/(nu log b), masses (1-r)r^(j-1), and fixed b,nu. Let h=-log r, a=h M, and use the uniform M-arm bank mu_M. If 0<a<=1/2, then
```
||D*mu_M - mean(D)||_infty
  <= C_(b,nu) M^(-2) [ exp(-c_(b,nu) M) + a(1+log(1/a)) ].
```
The usual O_(b,nu)(M^(-2)) bound applies for larger a. In particular, when 1-r is of order M^(-2), the same bank achieves O(M^(-3) log M). This concerns the limiting marked clock, not unrestricted Erdős #367 or a simultaneous number-of-labels estimate.

## Geometric Fourier coefficients without a logarithmic quadrature loss

For a frequency n put tau=2 pi n/(nu log b). Its Fourier coefficient is
```
(e^h-1) sum_(j>=1) exp(-h j) j^(-i tau).
```
The corresponding continuous integral with normalizing factor h is h^(i tau) Gamma(1-i tau). Uniformly in 0<h<=1 and real tau,
```
| lambda_hat(n) - h^(i tau) Gamma(1-i tau) | <= C h(1+|tau|).
```
To prove this, cut at the integer J=ceil(1+|tau|). The discarded initial sum and integral have modulus O(J) before multiplying by h. On [J,infinity), use the trapezoid comparison with unit panels for f(x)=exp(-h x)x^(-i tau). On each unit interval the difference between the integral and the integral of the linear interpolant is at most a constant times the integral of |f''| there, by the integral form of the interpolation remainder. The extra endpoint term is O(1). The total second-derivative bound is
```
int_J^infty |f''(x)| dx
 <= h + 2h |tau| int_J^infty exp(-h x)/x dx
      + |tau|(1+|tau|)/J
 <= h + 2|tau|/J + |tau|(1+|tau|)/J
 = O(1+|tau|).
```
Finally the normalization changes by O(h): |e^h-1-h|=O(h^2) and the absolute geometric sum is O(1/h). This proof avoids the extra log(1/h) that a first derivative comparison would introduce.

The classical identity |Gamma(1+i tau)|^2=pi|tau|/sinh(pi|tau|), with its continuous value at zero, bounds this term by C exp(-c |n|) at n≠0. Since every geometric coefficient is also at most one in modulus, we obtain
```
| lambda_hat(n) | <= C exp(-c |n|) + C min(1,h |n|),  n ≠ 0.
```

## Sum only the surviving grid harmonics

The uniform bank kills all frequencies except n=ell M. The transfer coefficients satisfy |P_hat(n)|<=C/n², so absolute summation gives an exponential term plus
```
(C/M²) sum_(ell>=1) min(1,a ell)/ell²
  <= (C'/M²) a (1+log(1/a)).
```
Split at floor(1/a) to see the two contributions. This makes the dependence on the joint scale explicit; it does not give a matching lower bound when hM tends to zero. It complements the [positive collision lower bound](./riemann-erdos367-phase-flattening-all-deficit-ratios.md) and the fixed-ratio uniform-grid upper bound.

## Actual positive tube exponent removes the bank logarithm

With the tube weights from [the Cantor quota formula](./heraclitus-erdos367-two-incommensurate-cantor-quota-ridges.md), replace the masses by proportional to `exp(-h j) j^kappa`, kappa>0 fixed. Then the stronger joint bound is
```
||D*mu_M - mean(D)||_infty
 <= C_(b,nu,kappa) M^(-2) [ exp(-c_(b,nu) M) + h M ],  h M <= 1/2.
```
In particular h of order M^(-2) now gives O(M^(-3)) with no logarithm.

For the proof use the same trapezoid comparison with f(x)=exp(-h x)x^(kappa-i tau), T=1+|tau|, J=ceil(T). Assume hT<=1, since outside that range the trivial bound suffices. Normalize by h^(kappa+1). The discarded prefix contributes O((hT)^(kappa+1)); the endpoint term is no larger. The second-derivative tail is at most a constant times
```
h² + h² T int_(hJ)^infty e^(-u)u^(kappa-1)du
   + h² T² int_(hJ)^infty e^(-u)u^(kappa-2)du.
```
The middle integral is bounded for kappa>0. The last integral is O(1+(hJ)^(kappa-1)) if kappa<1, O(1+log(1/(hJ))) if kappa=1 (when hJ<=1), and O(1) if kappa>1. Consequently the entire normalized error is O((hT)^s) for s=1+min(kappa,1)/2>1. The same estimate at n=0 controls the normalizer (which tends to Gamma(kappa+1)); the continuous numerator is h^(i tau)Gamma(kappa+1-i tau). Rotating its defining integral by angle -sign(tau) pi/4 gives an exponential bound in |tau| with a constant depending only on kappa. Therefore the nonzero discrete coefficient is bounded by C exp(-c |n|)+C min(1,(h |n|)^s). After retaining only ell M, the sum of min(1,(hM ell)^s)/ell² is O(hM), because s>1. This is precisely where the positive tube power removes the borderline harmonic sum of the purely geometric version.
