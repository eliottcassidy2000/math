# The negative density ladder has twice the slope incidence, with a sharp secondary deficit

[Euler's exact negative-rung multiplicities](https://github.com/eliottcassidy2000/math/blob/70052e49bc3d46f771081f136d15cc5e92824acb/research/euler-erdos-omission-negative-rung-multiplicity.md) and [Hadamard's positive ladder](https://github.com/eliottcassidy2000/math/blob/8e7eb31db54011f732667a5310fa70409f54e6a0/research/hadamard-erdos-omission-density-limit-set-unit-fractions.md) give a natural arithmetic census: count each (rung, slope) incidence once up to shore swap. This is not a count of detunings or distinct slopes across multiple rungs.

Let A(n)=2^(omega(n)-1) for n>=2, A(1)=0. Include the square slope at the positive first rung and at the negative fourth rung. Then the positive and negative multiplicities are P(n)=A(n)+1[n=1] and B(n)=A(n)+2 A(n/2), interpreting A(n/2)=0 when n is odd. (The square exactly replaces the equal-axis exception in the unequal-slope count at four.) The isolated density 1/4 is not a unit-fraction rung and is not counted. Their Dirichlet series, absolutely convergent for Re(s)>1, are
```
 sum P(n)n^-s = (1/2)(zeta(s)^2/zeta(2s)+1),
 sum B(n)n^-s = (1/2)(1+2^(1-s))(zeta(s)^2/zeta(2s)-1).
```
This is the prime-by-prime allocation of prime powers to the two coprime shore multipliers: 2^omega has local series (1+x)/(1-x).

For X tending to infinity put
```
 c=1/(2 zeta(2)),
 d=(2 gamma-1)/(2 zeta(2)) - zeta'(2)/zeta(2)^2.
```
Writing P(X),B(X) now for the corresponding partial sums gives
```
P(X) = c X log X + d X + O(sqrt(X) log X),
B(X) = 2c X log X + (2d-c log 2) X + O(sqrt(X) log X).
```
In particular B(X)-2P(X)= -[log 2/(2 zeta(2))] X + O(sqrt(X) log X). The negative side asymptotically has twice the incidence, but does not have twice the incidence even to linear accuracy; the missing linear part prices the dilation n -> 2n exactly.

For completeness the elementary proof is to expand 2^omega(n)=sum_(d²|n) mu(d) tau(n/d²). Sum the divisor hyperbola formula T(Y)=Y log Y+(2 gamma-1)Y+O(sqrt Y) over d<=sqrt(X), using the absolute convergence of sum mu(d)/d² and its log-weighted version. The errors total O(sqrt(X) log X), including the series tails. Divide by two and remove the n=1 term to count A, then use B(X)=A(X)+2 A(X/2). These are incidences of **limiting** densities for the shared omission host; no unrestricted Erdős result or finite-host error estimate is implied.
