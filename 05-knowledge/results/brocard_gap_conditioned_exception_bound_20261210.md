# Brocard: count exceptions by the generating prime gap

A third open proof line: [Brocard's conjecture](https://conjectures.io/problems/brocard-brocard-conjecture), pinned target `fc-v2-brocard-brocard-conjecture-bad8d38c7152fb324800c317-formalized`. The target asks for at least four primes strictly between consecutive prime squares past the initial pair. The estimates below prove a density-one statement and a pointwise large-gap sector, not the universal target. No novelty claim for the almost-all conclusion.

Let p⁺ be the next prime after p. Call p bad if (p²,(p⁺)²) contains at most three primes. For all sufficiently large R, uniformly for real 1≤D≤R,

    #{bad p∈[R,2R] : p⁺−p≥D}
       ≪ (R/D) (log log R / log R)².                         (1)

In particular,

    #{bad p≤R} ≪ R log log R / (log R)².                      (2)

Thus the fraction of exceptions among prime starts is O(log log R/log R). Separately, every sufficiently large bad p has p⁺−p≪p^(1/20).

## Transfer a sparse knot failure into an interval of energy

Inspired by the [prime-knot energy discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796891963038139), use the shortfall across all interior windows rather than just evaluating at the isolated start p². Set h=RD. If p is counted in (1), then

    (p⁺)²−p² ≥ 2RD+D² > 2h.

For every real t in [p²+h,p²+2h] the window (t−h,t] is inside the bad interval and hence has at most three primes. The parameter intervals for different consecutive prime squares are disjoint, have length h, and lie within [R²,8R²]. Since h≥R and t≍R², for sufficiently large R their contribution to

    ∫_(R²)^(8R²) |π(t)−π(t−h)−h/log t|² dt

is at least a constant times h³/(log R)² each. There is no conversion of an arbitrary almost-all result into a sparse pointwise claim; each bad point forces a positive-length set with the same deficiency.

[Zaccagnini, *Primes in almost all short intervals*, Acta Arith. 84 (1998), p. 225](https://bibliotekanauki.pl/articles/1390756.pdf#page=1) gives the Selberg integral upper bound on [X,2X]

    J(X,h) ≪ X h²/(log X)² · (log log X/log X)²

for X^(1/6)≤h≤X, by taking his ε(X)=0. Apply it on the three dyadic t-blocks from R² to 8R². Their h is at most R² and at least R; thus it is in the required range throughout. Comparing upper and lower energies proves (1).

## The small-gap boundary

For D≤log R, the dimension-two Selberg upper bound (e.g. [Goldston–Pintz–Yıldırım, equation (3.12)](https://arxiv.org/abs/1103.5886) with two shifts) gives, for each even d≤D,

    #{p∈[R,2R] : p,p+d both prime}
       ≪ R/(log R)² · ∏_(ℓ prime, ℓ>2, ℓ|d) (1+1/(ℓ−2)).

Odd shifts do not occur here. The sum of the displayed product over 1≤d≤D is O(D): expand over squarefree divisors v and bound the number of multiples by D/v. The resulting Euler product ∏_(ℓ>2)(1+1/(ℓ(ℓ−2))) converges. This says the total number of *all* consecutive prime gaps below D on the shell is O(RD/(log R)²). Combining with (1) and using D=max(2, log log R) proves the dyadic version of (2). Sum dyadically with starts below √R contributing only O(√R); the prime number theorem gives the stated fraction.

## Pointwise large-gap sector and the remaining gap

[Baker–Harman–Pintz, *The difference between consecutive primes, II*](https://www.cambridge.org/core/journals/proceedings-of-the-london-mathematical-society/article/abs/difference-between-consecutive-primes-ii/2EF13261B3B25458A25F41ED74AA2FC2) gives primes in intervals of length ≪x^0.525 at each sufficiently large location (the backward interval form converts to the forward one by slightly enlarging the constant). By Bertrand's postulate p⁺<2p, so all locations between the two squares are of order p². If the gap exceeds a sufficiently large constant times p^0.05, the square interval contains four disjoint such prime-containing windows. This proves the pointwise restriction on failures.

The obstruction remaining is to rule out the interfaces at *every* small generating gap, not just to make their number small. The local energy inequality (1) is too weak to certify an individual square interval: one genuine exception would still fit inside its mean-square budget. A rigorous next attempt would keep the prime-pair weight in the Selberg integral rather than bounding small gaps by all pairs independently.
