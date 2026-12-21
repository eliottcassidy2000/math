# The best weighted triple is an off-center progression at large primes

In the formal equal-frequency leakage model, the [all-odd-group minimax theorem](./hadamard-orbit-cap-fixed-mass-unbounded-helly.md) makes a one-outlier optimal from mass four onward. The next question is the best split **if at least three occupied sites are required**.

Fix m≥4 and write A=m−2. Among splits of weights (A,1,1) on the prime clock C_p, for every sufficiently large p the unique optimal shape, up to affine change and swapping the two unit marks, is
```
A·δ₀ + δ₁ + δ_(-2).
```
If m≥13 this is the optimum among **all** integral splits on at least three sites. The prime threshold can depend on the fixed m; the compactness proof below does not give it explicitly. This is a formal Fourier minimax statement, not a statement about actual prime gaps.

Use V(χ) for the unsigned-distance energy so that the unnormalized Fourier square is m²−2V. Exact leakage minimax amounts to minimizing max V. For the stated shape the limiting maximum as p→∞ is the maximum over −1≤c≤1 of
```
V_-(c) = 3A+1 + (3−A)c − 2A c² − 4c³,
c* = (√(A²−3A+9)−A)/6.
```
Here c=cos θ. The point c* is the unique global maximum (the other critical point is a local minimum, and the endpoint values are below V_-(0)). For finite large p the energy is maximized at one of the two angles 2πk/p bracketing arccos c*, since the strict isolated maximum is unimodal there. The mass-four limiting max V is approximately 7.0563, rather than the 7.5625 of the endpoint-weighted progression (A,1,1) on 0,1,2.

## Continuous slope classification

Consider the trigonometric polynomial A+z^a+z^b with z on the unit circle and distinct nonzero coprime exponents a,b. The sought geometric maximizer of its **minimum modulus** is a=1,b=−2, up to simultaneous negation and swapping. If a,b are both odd, z=−1 gives modulus A−2. Otherwise take a odd and b even.

If |a|≥3, on the roots z^a=−1 the phases z^b exhaust the |a|-th roots, by coprimality and parity. The root closest to −1 gives squared modulus at most (A−2)²+(A−1). If |a|=1 and |b|≥4, take the root of z^b=−1 closest to −1 instead; again the same upper bound holds. The proposed shape beats that bound strictly. For A≥3 its real part is at least A−9/8, since c+cos(2θ)≥−9/8, and (A−9/8)²>(A−2)²+(A−1). For A=2 the proposed V is ≤7+1/16: for c≤0 the excess over 7 is c−4c²(1+c)≤0, and for c≥0 use c−4c²≤1/16. This gives minimum modulus squared at least 15/8>1.

The remaining two choices are (1,2) and (1,−2). For c strictly between −1 and 0 the squared modulus for the plus choice is strictly smaller than for the minus choice, since their difference is 8c(1−c²). The plus maximum energy is 3A+1+(A+1)²/(8A), attained at c=−(A+1)/(4A). On c≥0 the minus energy is ≤3A+1 for A≥3, and for A=2 it is ≤7+1/16<7+9/16. At the boundary points c=−1,0 its values are strictly below the plus maximum as well. Therefore the minus choice is strictly better.

## Transfer from continuous slopes to sufficiently large primes

Normalize the doubled or heavier site to zero and one unit site to 1. A possible succession of other unit sites t_p on p→∞ yields grids (z,z^(t_p)) on the two-torus, where z ranges over p-th roots. If no fixed nonzero integer relation u+v t_p≡0 mod p occurs on an infinite subsequence, the grids equidistribute on the full torus by their Fourier moments. Then one can approach (−1,−1) and the minimum modulus tends to A−2, strictly below the proposed shape.

Otherwise pass to a subsequence with such a fixed relation and remove its greatest common divisor, harmless for sufficiently large p. Its two coefficients are nonzero and do not identify the two sites, since t_p is neither 0 nor 1. Reparameterizing by a v-th power gives exactly the p-grid of the fixed coprime polynomial with exponents (v,−u). Its minimum tends to its continuous minimum. The strict classification above defeats every fixed competing slope. If the slope is the optimal one, this very reparameterization already shows exact affine equivalence on the prime grids. Thus an infinite sequence of non-equivalent finite optimizers is impossible.

## Why no larger support can beat it at m≥13

The winning shape has max V≤(25/8)m−625/128 by its real-part lower bound. For any other shape on at least three sites, either the largest atom is m−3 or it is at most m−4. In the latter case concentrating mass into two parts of sizes m−4 and 4 maximizes the sum of squared masses under that cap, so the unequal-pair product mass P is at least 4m−16. Its unweighted Fourier mean is P, already above the proposed upper bound for m≥13.

If the largest atom is m−3, the remainder is either (2,1) or (1,1,1) because there are at least three sites. The [tilted moment identity](./hadamard-orbit-cap-fixed-mass-unbounded-helly.md) yields max V≥P+n_j/2 for any distance j carrying unordered pair mass n_j. Choose the distance from the large atom to an atom of largest residual weight. The two cases give lower bounds 4m−10 and (7m−15)/2 respectively. Both strictly exceed the proposed upper bound for m≥13. Hence only the weighted triple family remains.

An elementary scan of the mass-four weighted triples at primes 7,11,13,17,19,23,31,61,101,503,997 gives the stated shape each time; this scan is not a proof of any finite-prime threshold.
