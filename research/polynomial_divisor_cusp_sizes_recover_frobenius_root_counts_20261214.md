# Prime-power cusp sizes recover a Frobenius root-count distribution

In the [log-periodic clipped divisor model](https://github.com/eliottcassidy2000/math/blob/f3fe2cbfa168b07aad4b34551466573fff61fd92/research/polynomial_divisor_clipped_budget_log_two_phase_20261214.md), let m denote the odd integer labeling a cusp and let w(m) be the magnitude of its derivative jump. For a fixed odd prime ℓ, put s=ℓ−1. Under the tilted law with tilt τ=−log(log 2)/log 2, the exact large-j logarithmic magnitude is
```
log w(ℓ^j) = −s j log j − s j log log j + s(1+log K_ℓ)j + o(j),
K_ℓ = [pi/(s sin(pi/s))] sum_(h≥1) ρ_h (ℓ^τ h)^(1/s).
```
Here ρ_h is the relative density of good primes with h roots of the polynomial. By [Chebotarev and the Frobenius factorization law](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf), this is the fraction of elements of its finite Galois group fixing h roots. For a nonmonic polynomial replace its roots by their leading-coefficient multiples and ignore the finitely many primes dividing that coefficient. In particular, the cusp magnitudes for all fixed ℓ recover the complete distribution (ρ_h), not just its mean. The theorem concerns the **phase prefactor of the finite-prime model**, not whether actual polynomial values have balanced divisors.

## Isolate one odd prime in the cusp ledger

For the marked coordinate p, record odd part 1 when V_p≤1 and the odd part of 1+V_p otherwise. Under tilt let a_(p,0) be the probability of odd part 1 and a_(p,b) the probability of odd part ℓ^b for b≥1. The baseline B=∏a_(p,0)>0, since all but finitely many losses are O(p^−2) and each factor is positive. Independence and unique factorization give
```
w(ℓ^j) = B [z^j] F(z),
F(z) = ∏_p (1 + ∑_(b≥1) w_(p,b) z^b),    w_(p,b)=a_(p,b)/a_(p,0).
```
Indeed no odd factor other than ℓ can be present at a coordinate contributing to this cusp. Coordinates with h_p=0 are inert. On the others the geometric valuation law tilted by (1+V_p)^τ implies
```
w_(p,1) = (ℓ^τ h_p) p^(−s)(1+O(p^−1)),
w_(p,b) ≤ A^b p^(−(ℓ^b−1))  (b≥1)
```
for a constant A depending on the polynomial and ℓ. The leading contribution has 1+V_p=ℓ^b; the other possibilities are 2^cℓ^b and are geometrically smaller. The normalizer and a_(p,0) are uniformly bounded away from zero (retaining any fixed small primes is harmless).

This is an application of the [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): collapse the power-of-two part to the phase, but keep the odd multiplicative labels and use their separate weights before counting how many remain distinguishable.

## Saddle point and the irrelevance of repeated ℓ digits at this order

Take F_1(z)=∏(1+w_(p,1)z) and let R=z^(1/s). The prime number theorem in the finitely many Frobenius classes yields
```
z F_1'(z)/F_1(z) ~ K_ℓ R/log R,
log F_1(z) ~ s K_ℓ R/log R.
```
To see the constant, put p=Rt in each class h. The mean integrand is c_h/(c_h+t^s) with c_h=ℓ^τ h, and the log integrand is log(1+c_h/t^s). Their integrals are c_h^(1/s) times I_s and s I_s, respectively, where I_s=∫_0^∞ (1+t^s)^−1 dt=pi/[s sin(pi/s)]. First restrict t to a compact positive interval, then bound the tails by partial summation and the ordinary prime upper bound. The p^−1 relative errors do not change the asymptotics: omit a fixed finite initial segment, control the remaining relative errors uniformly, and send the initial cutoff to infinity. The same calculation for the variance integrand c_h t^s/(c_h+t^s)^2 gives variance comparable to R/log R.

For positive z, positivity gives F≥F_1 and
```
log(F/F_1) ≤ ∑_(b≥2) ∑_p log(1+(Az)^b / p^(ℓ^b−1)) = o(R/log R).
```
For details put r_b=ℓ^b−1 and T_b=(Az)^(b/r_b). Summing over all integers p≥2 instead gives at most the integral of log(1+(T_b/t)^r_b) over t>0, at most 2r_b T_b. Up to the first b with r_b≥4b log(Az)/log 2, there are O(log log z) indices with r_b=O(log z log log z), and b/r_b≤2/(ℓ²−1)<1/s; thus this part is o(R/log R). Starting with that first b, (Az)^b≤2^(r_b/4), and summing over integers p≥2 now bounds each term by O(2^(−r_b/2)); the tail is negligible.

Choose z_j so that the exact F_1 tilted Bernoulli mean is j. It exists uniquely by monotonicity and divergence of the mean. Then R_j~j log j/K_ℓ and log F_1(z_j)=s j+o(j). Cauchy's positive-coefficient bound gives the upper bound [z^j]F≤F(z_j)z_j^−j. For the lower bound use F_1 only: its coefficient is F_1(z_j) z_j^−j times the probability that the corresponding Bernoulli sum equals its integer mean j. This probability is (1+o(1))/sqrt(2 pi Var) by the same central local limit argument as in the [phase calculation](https://github.com/eliottcassidy2000/math/blob/c0412d70f27acea30cd907ca85f47cfbd98443ab/research/polynomial_divisor_clipped_budget_log_periodic_constant_20261214.md): each centered third-order contribution is O(q(1−q)|t|³), while the product of moduli is at most exp(−2 Var sin²(t/2)). Fourier inversion then gives the Gaussian central atom. Its logarithm is o(j). Substituting log z_j=s(log j+log log j−log K_ℓ+o(1)) proves the claim.

## What the phase knows

Divide K_ℓ by I_s ℓ^(τ/s). The result is the value at v=1/(ℓ−1) of the finite exponential sum ∑_(h≥1) ρ_h h^v. These sample points accumulate at zero. If two such finite sums agree on the samples, the identity theorem gives equality everywhere, and independence of the exponentials (a Vandermonde system in log h) gives every ρ_h for h≥1. The missing ρ_0 is one minus their sum. Omitting any fixed finite block of primes does not change these recovered proportions. This records **only** the fixed-point-count distribution, not the full Frobenius conjugacy class distribution or the Galois group.
