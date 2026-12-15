# The next entropy term and the near-total feasibility window

Sharpen the [near-exhaustive distinct-sampling law](https://github.com/eliottcassidy2000/math/blob/009f100d2a62f8cc63103e5cfc27e883363fafff/research/gilbreath-wheel-near-total-distinct-sampling.md). Let Y=log log X, ε=1/sqrt(Y), C≈1.06067769 the [extremal constant](https://github.com/eliottcassidy2000/math/blob/374efe60e27116e6006dc44d7b359310f2e37ab9/research/gilbreath-wheel-extremal-constant-and-average-three-flip-density.md), and λ_X=(X²−m)/(εX²). A wheel D is uniform among odd 11≤D≤X. Samples of m distinct endpoints on D are all-failures if all m require four flips; a wheel with fewer failing endpoints contributes probability zero.

Write H(u)=−u log u−(1−u)log(1−u), with its continuous value at u=1. If λ_X→λ>C then
```
−log Pr(all fail)
 = εX² [ (C/2) log Y + C(1−log C) − λ H(C/λ) + o(1) ].
```
This holds also with limit λ=C when Y(λ_X−C)→+∞, with the entropy term then zero. Moreover the largest feasible m over odd D≤X satisfies
```
m_max(X) = X² (1 − C/sqrt(Y) + O(Y^(-3/2))).
```
In particular the critical value lies in an O(1/Y) band in the λ coordinate. The theorem does not decide the precise center λ_X=C.

## Shrink the deterministic error and keep a dense reservoir

Use the quantitative [Mertens theorem in the fixed progression](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): the product of p/(p+1) over 5≤p≤y inert is its leading constant times (log y)^−1/2 times (1+O(1/log y)). Multiplication by the absolutely convergent correction ∏(1−p^−2)^−1 preserves that error. For any odd D≤X with D of order X, apply the deterministic lower-bound proof with y=log X in place of log D. The absent inert primes below y can only increase the product, while the reciprocal contribution of actual primes above y is O(1/Y). Thus R(D)≥Cε(1−O(1/Y)); the O(1/D) correction is negligible. Any feasible D in the regime m=X²(1−O(ε)) has D²≥m, so we need this only for D of order X.

For the matching reservoir choose y=(log X)/4. Form M from the inert primes 5≤p≤y to exponent two, except raise those p≤Y³ to exponent ceil(Y); include 3 to exponent ceil(Y). The fixed-progression prime number theorem gives log M∼y, since the extra exponents on p≤Y³ contribute O(Y⁴ log Y). Hence M=X^(1/4+o(1)). For p>Y³ the multiplicative exponent correction relative to p/(p+1) is bounded using Σ_{n>Y³}n^−3=O(Y^−6); for p≤Y³ the exponent correction is exponentially small in Y. The 3-factor is 5/6 plus an exponentially small term. Now log y=Y−log4, so the Mertens estimate gives U(M)≤Cε(1+O(1/Y)). Every odd multiple of M in [X−X/Y²,X] inherits this upper bound on R. The interval contains many such multiples, and their fraction is (1+o(1))/(MY²). Its logarithmic density cost O(log X) is negligible on scale εX².

On the reservoir D²=X²(1+O(Y^−2)). Combining these two bounds proves the stated feasibility window, since wheels with D² well below X² already lose by population size. It also ensures feasibility throughout the reservoir if Y(λ_X−C)→+∞.

## Use the complement, not an expansion of the last factors

Write K=D² and A=KR(D). For a feasible wheel the exact sampling probability, taking the complement of the selected set, is
```
P_D = binom(K−m,A) / binom(K,A).
```
At fixed A, it increases with K (expand the ratio over the A marked successful positions); at fixed K, it decreases with A. On any feasible wheel, K≤X² and K≥m imply
```
A ≥ εX² [C−O(ε+1/Y)].
```
For a uniform upper bound on P_D compare to population floor(X²) and success count floor(εX²[C−O(ε+1/Y)]) using a sufficiently large absolute constant. On the reservoir compare to its smallest population X²(1−O(Y^−2)) and success count ceil(εX²[C+O(1/Y)]), again using a sufficiently large constant. The latter pair is feasible by the margin above; the comparison directions follow from monotonicity.

In both comparison models, the scaled success count is C+o(1/log Y), and (K−m)/(εX²) tends to λ. Uniform Stirling gives the difference of the two entropies with additive O(log X). Specifically,
```
log binom(K,A) = A[log(K/A)+1]+O(A²/K+log X),
log binom(K−m,A) = (K−m) H(A/(K−m))+O(log X).
```
These formulas remain valid if A=K−m. The first contributes C/2 log Y + C(1−log C) after division by εX²; the second contributes λ H(C/λ). Averaging and paying the negligible reservoir cost proves the statement.

For fixed λ>C this also localizes the successful conditioning to (X²−D²)/(εX²)→0, stronger than D/X→1. A fixed positive physical deficit replaces λ by a smaller admissible number in the second entropy term, and h H(C/h) is strictly increasing in h>C (derivative −log(1−C/h)). Thus such a deficit carries a strictly larger exponential cost at scale εX². Similarly (R(D)sqrt(Y)−C)log Y→0 in probability under all-failure conditioning: an upward gap β/log Y in the scaled success fraction costs at least β/2 in the normalized exponent, while the downward direction is ruled out by the uniform lower bound.

Archive moves: [lonely-runner sleeve saturation](https://github.com/eliottcassidy2000/math/commit/279941250883f52d470d92bb666f21ff7eb06858) distinguishes zero remaining mass from zero available points; the [Moser and Morse shelves session](https://github.com/eliottcassidy2000/math/commit/f3c7420e4af53e9a1182c94caf337bc54f0cebb3) motivates retaining the deficit generating parameter at the boundary; the [unit-lift and Mertens archive](https://github.com/eliottcassidy2000/math/commit/a687aecc1428aaeedf4bddc387d5e9ebd0b1764d) juxtaposes local depths with progression products, made quantitative here by raising only the very small inert primes. These are proofs about finite residue-wheel sampling, not the actual prime array.
