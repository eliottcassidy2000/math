# Two composite-factor channels control the Hardy–Littlewood triangle deficit

The [nested triangle tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) has Δ(X)=binom(|A−B|+1,2), where A counts lower primes of gap-two pairs through X and B is the integer Hardy–Littlewood clock, asymptotic to C X/log²X with C=2C₂. Thus the requested o(N²) estimate needs the full main term, not just infinitude or a sieve upper bound.

Here is a reduction to an explicit **signed estimate on composite numbers**, using the open Elliott–Halberstam conjecture (EH) for the other inputs. It is a concrete choice of the one missing parity direction in [Bombieri's asymptotic sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa28/aa2828.pdf), not a new theorem that controls that direction. Each sum is over 2≤n≤X. Define
```
P   = Σ Λ(n+2) Λ(n)
Q₂  = Σ Λ(n+2) (Λ*Λ)(n) / log n
Q₃  = Σ Λ(n+2) (Λ*Λ*Λ)(n) / (log n)²
R   = 2Q₃ − Q₂.
```
The convolution is multiplicative-index Dirichlet convolution, not an additive shift. Both Q₂ and Q₃ only see composite n, with explicit ordered two- and three-prime-power factor registers. Using Λ on the factors (rather than deleting repeated factors by fiat) preserves the exact identities.

## Why only that balance remains

Let Λ_k=μ*log^k and U_k=Σ Λ(n+2)Λ_k(n)/(log n)^(k−1). Taking two or three derivatives of ζ and dividing by ζ, or expanding the divisor sums, gives
```
Λ₂ = (log n)Λ + Λ*Λ
Λ₃ = (log n)²Λ + (3/2)(log n)(Λ*Λ) + Λ*Λ*Λ.
```
In the second line the symmetric sum of log factors from the two-fold convolution is log n times that convolution. Consequently U₂=P+Q₂ and U₃=P+3Q₂/2+Q₃. These two rows have the common null direction (1,−1,1/2): calibrated totals still cannot see a unit gain in prime mass paired with a loss in two-factor mass and half a gain in three-factor mass. This is analogous to the tournament archive's contrast between a total score energy and a named mode, but here the missing direction is an explicit arithmetic linear combination.

Bombieri's EH consequence for k≥2 is Σ_(n≤X)Λ(n+2)Λ_k(n)=(kC+o(1))X(log X)^(k−1). Partial summation gives U₂=2CX+o(X) and U₃=3CX+o(X). Write E₂=U₂−2CX and E₃=U₃−3CX. The following identity is **unconditional** with those error definitions:
```
P − CX = R/2 + 2E₂ − E₃.
```
Therefore **on EH the Hardy–Littlewood deficit is subquadratic if and only if R=o(X)**. A proof of the open composite-factor balance 2Q₃−Q₂=o(X), together with EH, would prove the requested bound without having to estimate a sum supported directly on n and n+2 both prime. Conversely under EH, just proving one signed inequality for R would only control one side of the prime discrepancy. The prime-power terms in P contribute O(sqrt(X) log³ X), so weighted-to-unweighted partial summation transfers P~CX to A~B and conversely. Neither the two-moment calibration nor the nonnegativity of Q₂,Q₃ provides R=o(X).

An equivalent parity framing is that the calibrated nonnegative mixture Q₂+2Q₃ has expected total 2CX under EH, while R measures the imbalance of its two composite channels. This is a specific finite-factor version of the [shifted Möbius cancellation route in the Bombieri sieve](https://terrytao.wordpress.com/2016/07/17/notes-on-the-bombieri-asymptotic-sieve/#more-8930). It should not be confused with ordinary Chowla on all integers; the weights select special factorizations and the other argument is prime-weighted.

A direct next analytic test is to bound the signed composite weight 2(Λ*Λ*Λ)(n)/log²n−(Λ*Λ)(n)/log n against Λ(n+2), keeping the subtraction inside the convolution estimate. Bounding the two nonnegative pieces separately only reconstructs the sieve's parity-blind total. As an algebra check, divisor-sum evaluation against the displayed two identities through n=12,000 agreed to 7×10⁻¹³ in floating-point arithmetic; the exact proof is the divisor identity, not the numerical comparison.
