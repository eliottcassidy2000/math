# Coupled Gaussian wins: exact generating function and conditional angle law

Use the [four-orbit Gaussian minimum and base-p digit law](https://github.com/eliottcassidy2000/math/blob/03b25b5b64af1d4d377b48877d5ded1b7166c477/05-knowledge/results/four_orbit_gaussian_heat_minimum_and_repunit_shapes_20261212.md#when-the-coupled-rail-wins-and-how-often). For uniform integer cutoffs among 0,…,p^L−1, a strict coupled win occurs exactly at u=v>0, where u,v count the two marked residue-band visits. The projected state f is 0 initially and evolves by keeping its old value with probability ρ=1/p or redrawing from {−1,0,1} with weights (1/4,1/2,1/4). Let w_L be the probability of a strict win.

## The exact finite-cutoff series

Put D(s)=1+3ρ−ρ(3+ρ)s. The ordinary generating function is
```
Σ_{L≥0} w_L s^L
  = 4ρ/D(s)
    + (1−ρ)(1−ρ²s²) / [D(s) sqrt((1−s)(1+ρs)(1−ρs²))]
    − 1/[1−(1+ρ)s/2].
```
The square root is the formal branch with constant term 1.

For the derivation, let z mark u−v. There is an initial run of zero states of generating function 1/(1−ρs). Each refresh starts a new run with generating function
```
K=(1−ρ)s [1/(2(1−ρs)) + z/(4(1−ρsz)) + z^(−1)/(4(1−ρsz^(−1)))].
```
The bivariate series is 1/((1−ρs)(1−K)). To take the constant term in z, put c=ρs, b=(1−ρ)s, t=z+z^(−1). This series is (1+c²−ct)/(α−βt) where
```
α=(1−c−b/2)(1+c²)+(1−c)bc/2,
β=c(1−c−b/2)+(1−c)b/4.
```
The constant term of 1/(α−βt) is 1/sqrt(α²−4β²). Here α−2β=(1−c)²(1−s), α+2β=(1+c)(1−ρs²), and 4β=sD(s). These identities give the first two terms of the answer. Finally the event u=v=0 has probability ((1+ρ)/2)^L and must be subtracted.

For example multiplying the coefficients at p=73 by 73^L reproduces the four earlier exact counts for L=2,4,6,8. The same formula also gives the next asymptotic term:
```
w_L = sqrt((1−ρ)/(π(1+ρ)L)) *
      [1 + ( ρ(7+ρ)/(4(1−ρ²)) − 1/8 )/L + O_p(L^(−2))].
```
Indeed only s=1 is singular on the unit circle. The analytic multiplier of (1−s)^(−1/2) has logarithmic derivative ρ(7+ρ)/(2(1−ρ²)) at 1; expanding it at 1 and using the central-binomial coefficients gives the claimed correction.

## How much winning the coupled rail saves

Conditional on a strict win, write u=v=j>0. The Gaussian generator g has |g|=Q and argument 2j arg(πₚ), up to a fixed unit convention, where πₚ is a Gaussian prime over p. **That angle becomes uniformly distributed conditional on winning.** Indeed for any nonzero integer h let φ=2h arg(πₚ). This is nonzero modulo 2π, since πₚ/conjugate(πₚ) is not a root of unity (the two Gaussian prime ideals are distinct). Fourier-extracting u−v=0 leaves an integral of the marked transition matrices with three tilt factors e^(it+iφ), 1, e^(−it). The underlying three-state transition matrix is strictly positive. For each real t the three unit factors cannot all be equal: the middle fixes the value 1, the last would force t=0 modulo 2π, then the first would force φ=0. The maximum-entry triangle inequality therefore gives spectral radius strictly below one. By compactness in t this is uniform, so the marked expectation on ties decays exponentially for each fixed harmonic h. Removing the all-zero path costs only exponentially much. Dividing by the strict-win probability of order L^(−1/2) shows every nontrivial Fourier coefficient tends to zero.

Consequently, on a strict win the normalized gain over the Gaussian-even rail tends in law to
```
( |cos Θ| + |sin Θ| − 1 )/2,    Θ uniform on [0,2π).
```
Its mean is (4/π−1)/2. The winning set thus has density zero among the digit cutoffs, but the *conditional* gap usually remains a nonzero fraction of the scale Q. This is about the folded imbalance and still does not give a minimum physical lift cost.

[The independent seminar proof](https://github.com/eliottcassidy2000/math/blob/69e7513327ec7c2abae6cc6660b4fe22f5e0daeb/05-knowledge/results/conditional-gaussian-shapes-on-rare-heat-seams.md) strengthens the conditional angle conclusion to joint asymptotic independence from the normalized fluctuation of the tied visit count. The renewal generating function and its next-order coefficient above are separate finite-count information.
