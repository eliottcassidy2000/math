# Strip a Schur prime by reciprocal weight, not by the number of previous primes

The [chosen-contrast theorem](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1) lets a relative mixed chart be challenged with any prescribed contrast step in each smaller prime. Choosing nearly antipodal steps gives a uniform analytic cutoff independent of the number of those primes, whenever their reciprocal sum is controlled.

Let B=MR be squarefree, with R a prime not dividing M, and put s=∑_(p|M, p odd) 1/p. If s<1 and

    R(1−s)²/8 − 1/R > 1,

then every relative mixed chart overspends the stable budget. Thus a marked divisor frame Phi_(MR)(z^H)|D strips to Phi_M(z^(RH))|D exactly as in the [frame continuation](https://github.com/eliottcassidy2000/math/commit/b19969948e40d1e42f5fdddc192eccecad3bf292). No restriction on the prime support of H is needed.

## Two arcs carry the entire contrast

Normalize the physical circle to length one. In prime direction p choose step floor(p/2)/p, exactly 1/2 if p=2 and otherwise 1/2−1/(2p). A corner therefore lies, according to subset parity, in one of the two arcs

    [−s/2,0]  or  [1/2−s/2,1/2]  modulo 1.

Translations of this fixed contrast still span the full dual, so a nonzero common value must occupy a corner in every relative residue. Enlarging the corner set to these entire arcs can only lower the cost. The two complementary gaps each have length g=(1−s)/2. The distance to the two arcs is a tent on each gap and zero on the arcs. Its integral is g²/2=(1−s)²/8.

The normalized grid has R equispaced sample points, with arbitrary rotation relative to the arcs. The variation of the derivative of the distance function over one full circle is 8 (each tent contributes jumps +1,−2,+1). Composite trapezoid on mesh 1/R differs from the integral by at most 1/R²: on a mesh cell the integrated interpolation error is the integral of the second derivative measure against a kernel of supremum at most 1/(8R²). The periodic trapezoid is just the average of the R samples. Thus the actual sum of normalized distances is at least R(1−s)²/8−1/R, which exceeds the entire normalized stable budget 1 under the stated condition. This is a bound for all real center choices before imposing signed balance.

## An all-depth consequence

For example if the total sum of reciprocals of odd primes in a radical is ≤1/2, **every largest prime ≥37 can be stripped**, regardless of how many primes have already accumulated. At reciprocal sum ≤1/3 the sufficient threshold is 19. More generally iterate the numerical test with the current smaller-prime sum at each level, until reaching any solved ending frame. Ending at ≤4 primes invokes the [complete four-prime classification](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1); the conclusion keeps all actual signed differences, not just an injectivity implication. This gives high-support families with no exponential prime-gap requirement. When the reciprocal sum is near or above one the two arcs no longer pay enough and this theorem claims nothing about the remaining mixed charts.
