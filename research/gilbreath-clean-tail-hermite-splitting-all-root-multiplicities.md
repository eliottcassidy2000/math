# Hermite splitting at every normalized clean-tail root collision

The [double-root calculation](https://github.com/eliottcassidy2000/math/blob/ea6e2ae65627a73881cd1f860deb871a9063c4a0/research/gilbreath-off-core-bias-root-recovery-threshold-and-critical-splitting.md) extends to any root multiplicity of a fixed-degree normalized count polynomial, not just a critical all-live mixture.

Let Q_X be the normalized clean-tail polynomial at cutoff X and Q its normalized infinite limit; the j-th coefficient is multiplied by ∏(1−j/a)/(1−1/a)^j. Set S_l(X)=∑_(p>X) a_p^−l, ε=√S_2, and suppose max_(p>X) 1/a_p=o(ε). This holds for the full clean prime tail a_p=p−L for any fixed L: the [prime number theorem](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/) gives S_2~1/(X log X) by partial summation.

If c<0 is a root of multiplicity r of Q, the r nearby roots of Q_X are
```
c + i |c| ε ξ_j + o(ε),     j=1,…,r,
```
where ξ_j are the real roots of the probabilists' Hermite polynomial He_r. In particular for all sufficiently large cutoffs this cluster has no real root if r is even and exactly one real root if r is odd. For r=3 the displacements on the sqrt(S_2) scale are 0 and ±i√3 |c|, instead of the r=2 scale  ±i|c|. For several separated clusters the statement holds at each independently.

## Proof

Write Θ=x d/dx on polynomials of degree at most d. Inverting the omitted tail multiplier gives the exact diagonal operator
```
Q_X = exp[ Σ_(l≥2) (S_l/l)(Θ^l−Θ) ] Q.
```
This uses the ordinary logarithm series on j/a<1 for all sufficiently large omitted primes; the linear term cancels. Pass to y=(x−c)/ε. Now εΘ=(c+εy)d/dy tends in finite dimensional operator norm to cD_y. The l=2 part tends to c²D_y²/2. For l≥3, S_l/ε^l≤(max_(p>X) 1/(a_p ε))^(l−2), so the sum of the higher operators tends to zero by a geometric bound (the norm of εΘ is uniformly bounded); the linear subtraction also tends to zero. The input polynomial ε^−r Q(c+εy) tends coefficientwise to Q^(r)(c)y^r/r!. The local limit is consequently that prefactor times
```
exp(c² D_y²/2)y^r = (i|c|)^r He_r(y/(i|c|)).
```
The identity follows directly from the finite exponential formula. The Hermite polynomials have r real simple zeros: the Rodrigues formula gives orthogonality to every polynomial of smaller degree against positive Gaussian weight, which forces r distinct sign changes. If r is odd exactly one zero is 0 by parity and simplicity; otherwise none is 0. Small disjoint disks around the limiting zeros contain one nearby zero each by polynomial convergence, and the disk about 0 can be taken conjugation-symmetric, forcing its single root to be real. Every other disk stays off the real line. This proves the claim without factoring the finite count law.

Higher multiplicity is not excluded for abstract count seeds. For instance prescribe Q(x)=(1+b x)^d with b>0 small, and form the entering PGF by giving F(1+x) the coefficient binom(d,j)b^j/K_j. Expanding in z shows that each z^k coefficient has leading term binom(d,k)b^k/K_k>0 in b, and F(1)=1. This is an abstract seed law, not a claim that exact critical coefficients arise from a finite CRT prefix.

The local law diagnoses finite nonreal roots of normalized count polynomials; it does not make physical marked sites independent or predict prime packets.
