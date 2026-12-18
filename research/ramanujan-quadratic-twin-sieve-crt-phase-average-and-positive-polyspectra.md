# A sharp CRT phase average for all centered sieve moments

For both the [quadratic Armstrong sieve](https://github.com/eliottcassidy2000/math/blob/419da29a31b3390ce5d8f57c7e6048ca30f5d8ed/research/narcissistic-quadratic-third-moment-five-phase-exception.md) and the [parallel-twin sieve](https://github.com/eliottcassidy2000/math/blob/0ca5ff801d1b5a4eb936326db0c02ff8a30708a3/research/littlewood-parallel-twin-covariance-five-phase-and-seven-residual.md), let S be the mean-one CRT sieve series and Z=S−1. For fixed r≥2, write
```
K_r(t_1,...,t_(r−1)) = E_h [Z(h) · ∏_(i=1)^(r−1) Z(h+t_i)].
```
The expectation is on the product of the relevant residue fields with independent uniform coordinates. For W≥1 and independently varying t_i=a_i+Wn_i, with n_i anywhere in an integer interval of length H_i, the mean of K_r is
```
K_(r,W)(a_1,...,a_(r−1)) + O_r( Σ_i 1/H_i ),
```
**uniformly in W, interval translates, and phases**. Here K_(r,W) is the very same centered moment computed using only the Euler factors for primes dividing W, centering their product at 1. Thus for r=3 and W=5, the mixed-sign phase of the quadratic model has exact limiting signed mean **−2/729**, in both models. Individual lags in that phase still need not have that sign. The error gives an O(1) error in the *sum over one averaged lag*, with the others fixed, around its exact partial CRT projection. This is a lag-averaging theorem about Haar sieve moments, not a substitute for the pointwise arithmetic on primes or for the separate interval result in the underlying variable h.

## Proof by positive frequencies

At a relevant prime p, after choosing its nonzero shift unit d, the factor is
```
F_p(h)=1+[p c_p(h)−4]/(p−2)^2,
c_p=2·1_(h=0)+1_(h=d)+1_(h=−d).
```
Quadratic d is a square root of −1 at split primes p≥5; for the parallel twins indexed in units of six it is 1/3 for every p≥5. The profile c_p is the autocorrelation of the indicator of {0,d}, so its normalized Fourier coefficient at k is [2+2cos(2πkd/p)]/p. If a_p(k) denotes the Fourier coefficient of F_p, then a_p(0)=1 and 0≤a_p(k)≤4/(p−2)^2 for k≠0.

Finite Euler products converge in L^r for every fixed r. Indeed E F_p=1, E(F_p−1)^2=O(p^(−3)), and |F_p−1|≪1/p. These give an L² Cauchy bound by independence and bounded L^s norms for each integer s≥2, since E F_p^s=1+O_s(p^(−3)). Interpolate L² with a bounded higher norm. Write a(χ)=∏_p a_p(k_p) for a character χ, which has finitely many nonzero k_p. Then Z has coefficient a(χ) at χ≠1 and zero at 1. In the formula for K_r the coefficients of the character tuple (χ_1,...,χ_(r−1)) are
```
a(χ_0) a(χ_1) ... a(χ_(r−1)),     χ_0 = (∏_(i≥1) χ_i)^(−1),
```
provided no χ_i, including χ_0, is trivial. They are all nonnegative. This is a statement about centered joint moments, **not** a positivity claim about higher cumulants obtained by subtracting partition terms.

The series converges absolutely even if each summand is multiplied by the least common multiple Q of the character orders. At a prime p at which exactly j characters in the r-tuple are nontrivial, there are at most binomial(r,j)p^(j−1) local tuples with the required trivial product. Here j≥2. Their total contribution with the extra local lcm weight p is O_r(p^(−j)), so the product of the weighted absolute local totals is bounded by ∏_p(1+O_r(p^(−2))). This also justifies taking the limit of the finite Euler models in the Fourier formula, uniformly in lags.

A finite average of a nontrivial character evaluated along a step W is bounded by Q/H_i in modulus, by the geometric sum and the distance of a nontrivial Q-th root from 1. A character is constant along that progression exactly when its order divides W. Products of averages identify the surviving terms: each χ_i with i≥1 must have order dividing W, which forces the same for χ_0. The weighted absolute convergence gives the stated uniform error (and in fact O_r(1/min_i H_i) by choosing one killed direction per term). The same argument for a general integer matrix of lag steps projects onto the tuples whose combined character is trivial in each averaged direction; correlated sweeps are not simply independent averaging.

## The five-phase mean and why local pairs are enough

The factor at p=5 is identical in both models, since d=±2. In the five residue-multiset representatives (0,0,0), (0,0,1), (0,0,2), (0,1,2), (0,1,3), the limiting centered third means after independent averaging over the two lag classes are respectively
```
(18, −7, −2, 8, −2) / 729.
```
The negative mean at (0,0,2) does not contradict the positive exceptional witness at (247,260). It quantifies the phase as an ensemble instead of assigning one sign to every lag. Dispersive or signed tests of actual prime counts must still estimate their difference from this sieve forecast.

There is an elementary local reconstruction that explains why recording precise pair overlaps is stronger than recording their signs. For a selected subset of translated c_p factors, collect coincident translations with multiplicities. The sum over h of their product is:
- with one distinct translation of multiplicity m: 2^m+2;
- with two distinct translations of multiplicities m,n: 2^m+2^n at distance ±d, 1 at distance ±2d, 0 otherwise;
- with three distinct translations: 2^(multiplicity at the middle), if they are a translate of {−d,0,d}, and 0 otherwise;
- with four or more distinct translations: 0.

For three distinct residues the middle is exactly the vertex incident to two distance-±d edges (and the other edge has distance ±2d). This criterion also works modulo 5. Consequently **all local moments of any order are determined by the full labeled matrix of local two-point overlaps**, since those overlaps distinguish the four classes 0, ±d, ±2d and other. But the global signs of three pair covariances do not retain that matrix. This is a proof-level analogy to the [archived tournament overlap decomposition](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918): what transfers is the need to keep the labeled local intersections when assembling a higher-order statistic, not a theorem about tournament Hamilton paths implying a prime correlation. The normalization is the same kind of singular-series calibration used in [Gallagher's short-interval analysis](https://doi.org/10.1112/S0025579300016442); the Fourier projection above isolates the **lag** phases, not the hard prime estimates.

Exact five-factor check: the unnormalized numerators p·c−4 at p=5 are (6,−4,1,1,−4). For each ordered lag pair sum their translated triple product and divide by 5·9³. With (i,j)=(0,0),(0,1),(0,2),(1,2),(1,3), the sums divided by 5 are (18,−7,−2,8,−2).

AI-assisted proof.
