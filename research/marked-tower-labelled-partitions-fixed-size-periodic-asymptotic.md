# Labelled partition marks at fixed size: the rare two-stage law has a periodic constant

For a uniform *labelled set partition* of n, let H be the number of strict stages of its one-level marked tower. By the [height criterion](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), H=2 exactly when the singleton count is a>=2 and there is exactly one block of size a. The [independent-Poisson estimate and exact coefficient](https://github.com/eliottcassidy2000/math/blob/f08adf9271d0cdd8524051ed2906e8ae70703373/research/marked-permutation-towers-labelled-partition-exact-formula.md) extend to the actual fixed-size distribution, including its leading oscillation.

Let R e^R=n, let a_*=eR−(1/2)log(2 pi eR), and theta={a_*}. Define the positive continuous one-periodic function
```
Phi(theta) = sum_(j in Z) exp(2(theta−j)−exp(theta−j)).
```
Then the exact leading probability is
```
Pr_n(H=2) = (R/n) [Phi(theta)+o(1)].
```
In particular this is not a constant times R/n with a single asymptotic constant. Conditional on H=2 and along a subsequence theta->t, the first arity a minus floor(a_*) converges on the integers, with probabilities proportional to exp(2(t−j)−exp(t−j)). Unlike the [uniform integer partition model](https://github.com/eliottcassidy2000/math/blob/f9974612016d7c7a9aa825013f4cac8ff4e4c94b/research/marked-permutation-towers-random-integer-partitions.md), height two is rare and its arity has bounded lattice fluctuations around eR−(log R)/2.

## Exact conditioning and a uniform local envelope

Take independent Poisson Z_j of means l_j=R^j/j! for j>=1 and condition on T=sum j Z_j=n. This gives the uniform labelled partition multiplicity law: the factor R^n is common to all count vectors in the conditioning, and remaining weights are the standard 1/prod (j!)^(Z_j) Z_j! labelled counts. Write T_a for the sum omitting j=1 and j=a, and sigma²=e^R(R²+R). By independence the probability of a given eligible a is exactly
```
e^(-R) l_a^2 e^(-l_a) * Pr(T_a=n−2a)/Pr(T=n).
```

The following elementary Fourier estimates control the conditioning. Uniformly for all omitted a>=2 and integer targets k, Pr(T_a=k)=O(1/sigma). For |t|<=1/(3R), use all j with |j−R|<=sqrt(R) other than the excluded ones. Stirling gives l_j>=c e^R/sqrt(R) there and 1−cos(jt)>=c j² t², so the characteristic-function modulus is bounded by exp(−c sigma² t²). For 1/(3R)<=|t|<=pi, choose two consecutive unexcluded j,j+1 in that same interval. The triangle inequality for e^(i(j+1)t) and e^(ijt) gives
```
(1−cos(jt))+(1−cos((j+1)t)) >= (1−cos t)/2.
```
Hence the characteristic-function modulus is at most exp(−c e^R/R^(5/2)), uniformly on that range. Fourier inversion gives the bound.

The same estimates yield Pr(T=n)~1/(sqrt(2 pi) sigma) and, uniformly for a−a_* in any fixed bounded interval, Pr(T_a=n−2a)~1/(sqrt(2 pi) sigma). Indeed for a in that interval l_a=O(1) by Stirling, the mean adjustment R+a l_a and target shift 2a are O(R)=o(sigma), and the relative variance adjustment is o(1). The third-moment bound for the exponent expansion is sum j³ l_j=e^R(R³+3R²+R)=o(sigma³). Rescaling t by sigma and dominated convergence on the small arc now yield the Gaussian local constant; the large arc is negligible by the previous estimate. Thus conditioning preserves the local leading weight at each central lattice offset and is uniformly bounded elsewhere.

## Summing the lattice offsets

Stirling gives log l_a=a_*−a+o(1) for bounded a−a_*. The sum of the l_a² e^(-l_a) outside a fixed-width neighborhood of a_* has uniformly vanishing limsup as that width tends to infinity. For a<=2R and a>=2, unimodality and Stirling give l_a>=c R², so those terms have negligible total. For a>=2R the successive ratios l_(a+1)/l_a=R/(a+1) are at most 1/2. To the right of a_* the small means therefore decay geometrically, and to the left they grow at least geometrically and e^(-l_a) suppresses the tail. Combining this tail bound with the uniform local envelope allows summation of the fixed-offset local law. Since e^(-R)=R/n, this proves the formula.

The Fourier coefficient at integer h of Phi is Gamma(2−2 pi i h), by unfolding the sum and putting u=exp(theta−j). Its mean is one and the first nonconstant coefficient is nonzero. The center a_* tends to infinity with increments tending to zero along integer n, so its fractional parts accumulate at every phase; the oscillation is genuine. All logarithms in the formulas for R and a_* are natural.
